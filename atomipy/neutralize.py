"""Net charge of a system, before or after force-field assignment, and the
number of counter-ions that neutralize it.

The charge is worked out per residue group (``molid`` + ``resname``):

* a group whose atoms already carry charges (any non-zero ``charge``) uses them
  as assigned, e.g. after ``minff``/``clayff`` or a parametrized organic;
* water is neutral; monatomic ions take their formal charge (``Na`` +1, ``Ca`` +2, ...);
* DNA/RNA takes the exact force-field charges (default amber14sb_OL24, incl.
  termini and 5'-phosphates), with -1 per phosphorus as a fallback;
* an uncharged organic group (contains both C and H) is taken as neutral and
  reported in the warnings, since formal oxidation states are meaningless for it;
* anything else (mineral frameworks, oxides, carbonates, ...) is the sum of formal
  oxidation states, which equals the MINFF/CLAYFF layer charge (e.g. -1 per
  octahedral Mg-for-Al substitution).
"""
from collections import OrderedDict

from .charge import get_formal_charge, monatomic_ion_charge

WATER_RESNAMES = {'SOL', 'WAT', 'HOH', 'H2O', 'SPC', 'SPCE', 'TIP3', 'TIP3P', 'OPC', 'OPC3',
                  'TIP4', 'TIP4P', 'TIP5', 'TIP5P', 'WATER'}
_NUCLEIC_BASES = {'DA', 'DC', 'DG', 'DT', 'DU', 'A', 'C', 'G', 'U', 'RA', 'RC', 'RG', 'RU'}


def _is_nucleic(resname):
    rn = str(resname or '').strip().upper()
    if rn in _NUCLEIC_BASES:
        return True
    return len(rn) > 1 and rn[-1] in 'N53' and rn[:-1] in _NUCLEIC_BASES


def _element(atom):
    el = str(atom.get('element') or '').strip()
    if el:
        return el[0].upper() + el[1:].lower()
    t = ''.join(c for c in str(atom.get('type') or atom.get('fftype') or '') if c.isalpha())
    return (t[:1].upper() + t[1:2].lower()) if t else ''


def _assigned(atoms):
    return any(isinstance(a.get('charge'), (int, float)) and a.get('charge') != 0 for a in atoms)


def _nucleic_charge(atoms):
    """Exact force-field charge of nucleic-acid atoms; -1 per P if that fails."""
    try:
        from .nucleic_top import (DEFAULT_FF, _ForceField, _looks_periodic, _residues,
                                  build_chain_topology, find_ff_dir)
        ff = _ForceField(find_ff_dir(DEFAULT_FF))
        periodic = _looks_periodic(atoms)
        q = 0.0
        for residues in _residues(atoms).values():
            top = build_chain_topology(atoms, residues, ff, periodic=periodic)
            q += sum(r['charge'] for r in top['atoms'])
        return q, None
    except Exception as e:  # missing force field, unknown atom names, ...
        n_p = sum(1 for a in atoms if _element(a) == 'P')
        return -float(n_p), f"nucleic acid charge estimated as -1 per phosphorus ({n_p} P): {e}"


def net_charge(atoms, return_details=False):
    """Net charge of ``atoms``, using assigned charges where present.

    Parameters
    ----------
    atoms : list of dict
        Any system: mineral, solvent, ions, DNA/RNA, organics, or a mix.
    return_details : bool
        Also return a dict with the charge per source and any warnings.

    Returns
    -------
    float, or (float, dict) if ``return_details``
        The details dict has ``by_source`` ({'assigned', 'ions', 'nucleic',
        'formal', 'water', 'organic'} -> charge) and ``warnings`` (list of str).
    """
    groups = OrderedDict()
    for a in atoms:
        groups.setdefault((a.get('molid'), str(a.get('resname') or '').strip().upper()), []).append(a)

    by_source = OrderedDict((k, 0.0) for k in ('assigned', 'ions', 'nucleic', 'formal', 'water', 'organic'))
    warnings, nucleic, organic = [], [], []
    for (_, resname), grp in groups.items():
        if _assigned(grp):
            by_source['assigned'] += sum(float(a.get('charge') or 0.0) for a in grp)
        elif resname in WATER_RESNAMES:
            continue
        elif all(monatomic_ion_charge(a) is not None for a in grp):
            by_source['ions'] += sum(monatomic_ion_charge(a) for a in grp)
        elif _is_nucleic(resname):
            nucleic.extend(grp)
        else:
            els = {_element(a) for a in grp}
            if 'C' in els and 'H' in els:
                organic.append(resname or '?')
            else:
                by_source['formal'] += sum(get_formal_charge(_element(a)) for a in grp)

    if nucleic:
        q, warn = _nucleic_charge(nucleic)
        by_source['nucleic'] = q
        if warn:
            warnings.append(warn)
    if organic:
        names = ', '.join(sorted(set(organic)))
        warnings.append(f"uncharged organic residue(s) {names} counted as neutral; assign their "
                        "charges first (parametrize before neutralizing) if they are charged")

    total = sum(by_source.values())
    return (total, {'by_source': dict(by_source), 'warnings': warnings}) if return_details else total


def ion_charge(ion_type):
    """Formal charge of a counter-ion label: 'Na' +1, 'Ca' +2, 'Cl' -1, 'Ca2+' +2, ..."""
    q = monatomic_ion_charge({'type': ion_type, 'element': ion_type, 'resname': ion_type})
    if q is None:
        raise ValueError(f"'{ion_type}' is not a recognised monatomic ion")
    return q


def neutralizing_ions(atoms, ion_type, tol=0.05, verbose=True):
    """Number of ``ion_type`` ions that bring the net charge of ``atoms`` to zero.

    Parameters
    ----------
    atoms : list of dict
        The system to neutralize (see ``net_charge``).
    ion_type : str
        Counter-ion, e.g. 'Na', 'K', 'Ca', 'Cl'. Its sign must be opposite to the
        system's net charge.
    tol : float
        How far the net charge may be from an integer before it is rejected.
    verbose : bool
        Print the net charge, its sources and the resulting ion count.

    Returns
    -------
    (int, float)
        Number of ions to add, and the system's net charge before adding them.

    Raises
    ------
    ValueError
        If the net charge is not close to an integer, the ion has the same sign as
        the system, or the charge is not a whole multiple of the ion's charge.
    """
    q, details = net_charge(atoms, return_details=True)
    z = ion_charge(ion_type)
    q_int = round(q)
    if abs(q - q_int) > tol:
        raise ValueError(f"net charge {q:+.4f} is not close to an integer; cannot neutralize exactly")
    if verbose:
        parts = ', '.join(f"{k} {v:+.4g}" for k, v in details['by_source'].items() if v)
        print(f"neutralize: net charge {q:+.4f} ({parts or 'all neutral'})")
        for w in details['warnings']:
            print(f"neutralize: warning: {w}")
    if q_int == 0:
        if verbose:
            print("neutralize: system is already neutral, no ions added")
        return 0, q
    if (q_int > 0) == (z > 0):
        need = 'an anion (e.g. Cl)' if q_int > 0 else 'a cation (e.g. Na, K, Ca)'
        raise ValueError(f"net charge is {q_int:+d}, so {ion_type} ({z:+g}) cannot neutralize it; use {need}")
    n, rem = divmod(abs(q_int), int(abs(z)))
    if rem:
        raise ValueError(f"net charge {q_int:+d} is not a whole multiple of {ion_type} ({z:+g}); "
                         "use a monovalent ion")
    if verbose:
        print(f"neutralize: adding {n} {ion_type} ({z:+g} each)")
    return n, q
