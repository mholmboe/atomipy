"""Export a mineral/water/ion system in the MATLAB atom toolbox's GROMACS layout.

The atom toolbox's example cases (ATOM_scripts_lecture/MINFF/GMINFF_3W_NaMMT,
CLAYFF/CLAYFF_3W_NaMMT, ...) run from a fixed directory layout::

    job1.sh                      # sets the variables, then sources run_0..run_4
    run_0_settings.sh            # gmx command names (local machine or cluster)
    run_1_em.sh ... run_4_md.sh  # write each .mdp and run grompp + mdrun
    gmx_minff/                   # "$I"_"$J", the molecule directory
        topol.top
        preem.gro
        index.ndx
        MMT_minff_1.itp, MMT_minff_2.itp, ...   # one moleculetype per layer
        min.ff/

:func:`write_atom_workflow` writes that layout, so a system built in atomipy (or
the atomipy web module) runs with the same scripts as atom's examples.

Conventions, chosen to match atom's examples:

* The force field, water model and ion set are NOT defined in ``topol.top``. They
  are variables in ``job1.sh`` (``forcefield``, ``watermodel``, ``ions``) that the
  run scripts pass to grompp through the mdp line
  ``define = -D$watermodel -D$forcefield -D$ions ...``. One ``topol.top`` then
  serves every variant, and a ``#define`` in the ``.top`` can never clash with a
  different ``-D`` in the mdp (that loads two parameter sets and grompp stops on
  duplicate atomtypes).
* Each mineral layer (one molid) is its own moleculetype, named
  ``<resname>_<k>`` (``MMT_1``, ``MMT_2``, ...), as atom's index groups and
  ``comm-grps`` expect.
* Monatomic ions follow min.ff/ions.itp: residue and moleculetype ``Na``, atom name
  ``Na+``.
* CLAYFF layers carry CLAYFF's O-H bond (0.1 nm, 463700) on each O-H line of the
  .itp, since min.ff's bondtypes hold MINFF's values in every mode.
* Each mineral ``.itp`` has one ``#ifdef POSRES`` block restraining every atom, and
  the EM and NVT scripts define ``-DPOSRES``.

Only mineral + water + monatomic-ion systems are supported. Organic (GAFF) and
nucleic (OL24) components need the merged topology from
:func:`atomipy.merge_top.write_merged_top` instead.
"""

import os
import shutil
from typing import Dict, List, Optional, Sequence, Tuple

from .._provenance import provenance_string

_TEMPLATES = os.path.join(os.path.dirname(__file__), 'templates')
_RUN_SCRIPTS = ('run_0_settings.sh', 'run_1_em.sh', 'run_2_nvt.sh', 'run_3_npt.sh',
                'run_4_md.sh')

# Water model -> (include file in min.ff, define), as write_merged_top maps them.
_WATER_FILES = {
    'spce': 'spce', 'spc': 'spc', 'tip3p': 'tip3p', 'opc3': 'opc3', 'tip3pfb': 'tip3p-fb',
    'opc': 'opc', 'tip4p': 'tip4p', 'tip4pew': 'tip4pew', 'tip4pfb': 'tip4p-fb',
}


def _min_ff_dir() -> str:
    return os.path.join(os.path.dirname(os.path.dirname(__file__)), 'ffparams', 'min.ff')


def ion_atom_names(ions_itp: Optional[str] = None) -> Dict[str, str]:
    """Map each ion moleculetype in min.ff/ions.itp to its atom name.

    For example ``{'Na': 'Na+', 'Ca': 'Ca2+', 'Cl': 'Cl-', ...}``. The names are
    the same in every ion set, so the first one found wins.
    """
    path = ions_itp or os.path.join(_min_ff_dir(), 'ions.itp')
    out: Dict[str, str] = {}
    try:
        with open(path, encoding='utf-8') as fh:
            lines = [l.split(';', 1)[0].strip() for l in fh]
    except OSError:
        return out
    section, molname = None, None
    for s in lines:
        if not s:
            continue
        if s.startswith('['):
            section = s.strip('[] ').lower()
            continue
        if s.startswith('#'):
            continue
        cols = s.split()
        if section == 'moleculetype':
            molname = cols[0]
        elif section == 'atoms' and molname and len(cols) >= 5 and molname not in out:
            out[molname] = cols[4]
    return out


def _split_components(atoms) -> Tuple[List[List[int]], List[int], List[int], List[int]]:
    """Return (mineral layers, ion indices, water indices, other indices).

    Each mineral layer is the list of atom indices sharing one molid, in order of
    first appearance.
    """
    from ..composition import classify_atom, _mineral_atomtypes
    mt = _mineral_atomtypes()
    layers: Dict[object, List[int]] = {}
    ions, water, other = [], [], []
    for i, a in enumerate(atoms):
        c = classify_atom(a, mt)
        if c == 'mineral':
            layers.setdefault(a.get('molid', 1), []).append(i)
        elif c == 'ion':
            ions.append(i)
        elif c == 'water':
            water.append(i)
        else:
            other.append(i)
    return list(layers.values()), ions, water, other


def _ndx_block(name: str, idx: Sequence[int]) -> str:
    """One index group, 15 numbers per line as gmx make_ndx writes them (1-based)."""
    lines = [f'[ {name} ]']
    nums = [i + 1 for i in idx]
    for k in range(0, len(nums), 15):
        lines.append(' '.join(f'{n:>4d}' for n in nums[k:k + 15]))
    return '\n'.join(lines) + '\n'


def write_index(atoms, path: str, layer_names: Sequence[str], mineral_name: str,
                layers, ions, water) -> List[str]:
    """Write atom's index groups and return their names, in file order.

    The groups mirror atom's run_make_ndx.sh: System, one per layer (MMT_1, ...),
    Ion, Water, Water_and_ions, one per ion species (Na, ...), the whole mineral
    (MMT), mineral hydroxyl H (Ho), water O (Ow) and water H (Hw). Empty groups are
    skipped, since grompp rejects an empty group in comm-grps or tc-grps.
    """
    n = len(atoms)
    groups: List[Tuple[str, List[int]]] = [('System', list(range(n)))]
    for nm, layer in zip(layer_names, layers):
        groups.append((nm, list(layer)))
    groups.append(('Ion', list(ions)))
    groups.append(('Water', list(water)))
    groups.append(('Water_and_ions', sorted(list(ions) + list(water))))
    species: Dict[str, List[int]] = {}
    for i in ions:
        species.setdefault(str(atoms[i].get('resname') or 'ION'), []).append(i)
    for sp, idx in species.items():
        groups.append((sp, idx))
    mineral = sorted(i for layer in layers for i in layer)
    groups.append((mineral_name, mineral))
    groups.append(('Ho', [i for i in mineral
                          if str(atoms[i].get('type') or '').upper().startswith('H')]))
    groups.append(('Ow', [i for i in water
                          if str(atoms[i].get('type') or '').upper().startswith('O')]))
    groups.append(('Hw', [i for i in water
                          if str(atoms[i].get('type') or '').upper().startswith('H')]))
    seen, written = set(), []
    with open(path, 'w', encoding='utf-8') as f:
        for name, idx in groups:
            if not idx or name in seen:
                continue
            seen.add(name)
            f.write(_ndx_block(name, idx))
            written.append(name)
    return written


def _job_script(*, I: str, J: str, energygrps: str, tcgrps: str, commgrps: str,
                watermodel: str, forcefield: str, ions: str) -> str:
    return f"""#!/bin/bash
# {provenance_string()} — atom-layout GROMACS workflow

## SET TWO MOLECULE/FILENAME KEYWORDS ############################
I={I} # Keyword describing system
J={J} # Keyword describing forcefield
moldir="$I"_"$J"

## SET MAIN DIRECTORY TO CURRENT PATH ############################
gmx_run=$(pwd)
echo "home directory of the gromacs simulations set to $gmx_run"

## MDP SETTINGs ##################################################
energygrps="{energygrps}"
tcgrps="{tcgrps}"
commgrps="{commgrps}"

# Variables controlling the LJ parameters. topol.top includes
# min.ff/forcefield.itp, which pulls in ffnonbonded.itp. These are passed to
# grompp as -D flags on the mdp define line; topol.top defines none of them.
watermodel="{watermodel}"
forcefield="{forcefield}"
ions="{ions}"

Sleep=0     # Seconds to pause after each stage

cluster=$1		# Passed variable 1 (machine) from caller, leave empty if local machine
ncores=$2		# Passed variable 2 (number of proc.) from caller, leave empty if local machine

## RUN THE SIMULATION SCRIPTS ####################################
source ./run_0_settings.sh $cluster $ncores
source ./run_1_em.sh 1000 100             # Run energy minimization
source ./run_2_nvt.sh 50000 1000          # Run position restraints in an NVT simulation, i.e. we run at constant n_particles, volume and temperature
source ./run_3_npt.sh 100000 1000         # Run NPT simulation, i.e. we optimize volume by running at constant pressure
source ./run_4_md.sh 1000000 1000         # Run the MD equilibration simulation, i.e. we run NVT at constant n_particles, volume and temperature
"""


def write_atom_workflow(
    atoms,
    Box,
    out_dir: str,
    *,
    mineral_ff: str = 'minff',
    minff_variant: str = 'MINFF_k500',
    water_model: str = 'opc3',
    ion_model: Optional[str] = None,
    angle_ka: Optional[float] = 500.0,
    posres_fc: Optional[float] = 1000.0,
    system_name: Optional[str] = None,
    keyword: str = 'gmx',
    copy_min_ff: bool = True,
) -> dict:
    """Write a system as an atom-toolbox GROMACS workflow directory.

    Parameters
    ----------
    atoms : list of dict
        Mineral layers (one molid per layer) plus optional water and monatomic
        ions, with MINFF/CLAYFF atom types and charges assigned.
    Box : list
        Box in Å (3 or 9 values; a 9-value triclinic box keeps its tilt in the .gro).
    out_dir : str
        Directory for job1.sh and the run scripts. The topology goes into
        ``out_dir/<keyword>_<J>`` where J is 'minff' or 'clayff'.
    mineral_ff : 'minff' or 'clayff'
    minff_variant : str
        The ``forcefield`` value written into job1.sh, e.g. 'MINFF_k500' or, for
        CLAYFF, 'CLAYFF_EXT' (the default for mineral_ff='clayff') or 'CLAYFF_2004'.
        Tailored TMINFF sets are not supported.
    water_model : str
        Water model, e.g. 'opc3', 'spce', 'tip4pew'.
    ion_model : str, optional
        Ion set define, e.g. 'OPC3_IOD_LM'. Defaults to ``<WATER>_IOD_LM`` and is
        replaced by a set that provides every ion present, if needed.
    angle_ka : float or None
        Ka for the mineral O-M-O / M-O-M angles; None writes no angles (CLAYFF).
    posres_fc : float or None
        Force constant of the ``#ifdef POSRES`` block in each layer .itp.
    system_name : str, optional
        Text for the ``[ system ]`` section.
    keyword : str
        The ``I`` keyword of job1.sh (atom's examples use 'gmx' or 'MMT').
    copy_min_ff : bool
        Copy atomipy's min.ff next to topol.top.

    Returns
    -------
    dict with the paths written and the job1.sh variables.
    """
    from ..merge_top import (_build_mineral_itp, _write_one_mineral_moleculetype,
                             _resolve_ion_define, _remap_ion_molnames, CLAYFF_OH_BOND)
    from ..minff_defines import minff_defines
    from ..write_conf import gro as write_gro

    atoms = [dict(a) for a in atoms]       # never mutate the caller's atoms
    layers, ions, water, other = _split_components(atoms)
    if other:
        kinds = sorted({str(atoms[i].get('resname')) for i in other})
        raise ValueError(
            f"write_atom_workflow supports mineral + water + monatomic ions only; "
            f"{len(other)} atom(s) in residue(s) {', '.join(kinds)} are none of these. "
            "Use write_merged_top for organic or nucleic components.")
    if not layers:
        raise ValueError("write_atom_workflow: no mineral atoms found")

    mineral_ff = mineral_ff.lower()
    J = 'clayff' if mineral_ff == 'clayff' else 'minff'
    if mineral_ff == 'clayff' and not minff_variant.upper().startswith('CLAYFF'):
        minff_variant = 'CLAYFF_EXT'
    flags = minff_defines(minff_variant)
    if len(flags) != 1:
        raise ValueError(
            f"minff_variant={minff_variant!r} needs {len(flags)} defines "
            f"({', '.join(flags)}); tailored TMINFF sets are not supported here")
    forcefield = flags[0]

    wm = water_model.lower().replace('/', '').replace('-', '')
    if wm not in _WATER_FILES:
        raise ValueError(f"unknown water model {water_model!r}; "
                         f"choose one of {', '.join(sorted(_WATER_FILES))}")
    watermodel = wm.upper()

    # Ion names: residue/moleculetype 'Na', atom name 'Na+' (min.ff/ions.itp).
    from ..composition import _gromacs_mol_name
    atom_names = ion_atom_names()
    ion_mols = []
    for i in ions:
        mol = _gromacs_mol_name(atoms[i])
        atoms[i]['resname'] = mol
        ion_mols.append(mol)
    ions_define = _resolve_ion_define(ion_model or f'{watermodel}_IOD_LM', wm,
                                      ion_molnames=sorted(set(ion_mols)))
    if ions:
        uniq = [(m, 1) for m in sorted(set(ion_mols))]
        remap = {orig: new for (orig, _), (new, _) in
                 zip(uniq, _remap_ion_molnames(uniq, ions_define))}
        for i in ions:
            mol = remap.get(atoms[i]['resname'], atoms[i]['resname'])
            atoms[i]['resname'] = mol
            atoms[i]['type'] = atom_names.get(mol, atoms[i].get('type'))
    for i in water:
        atoms[i]['resname'] = 'SOL'

    # Mineral layers -> one moleculetype each, MMT_1, MMT_2, ...
    stem = str(atoms[layers[0][0]].get('resname') or 'MIN').strip() or 'MIN'
    layer_names = [f'{stem}_{k}' for k in range(1, len(layers) + 1)]

    moldir = os.path.join(out_dir, f'{keyword}_{J}')
    os.makedirs(moldir, exist_ok=True)
    box3 = list(Box)[:3] if Box is not None else None
    itp_files = []
    for k, (name, layer) in enumerate(zip(layer_names, layers), start=1):
        layer_atoms = [atoms[i] for i in layer]
        itp = _build_mineral_itp(layer_atoms, list(Box) if Box is not None else box3)
        fname = f'{stem}_{J}_{k}.itp'
        with open(os.path.join(moldir, fname), 'w', encoding='utf-8') as mf:
            mf.write(f'; {provenance_string()} — {name}, layer {k} of {len(layers)}\n\n')
            _write_one_mineral_moleculetype(
                mf, itp, name, angle_ka=angle_ka, posres_fc=posres_fc,
                oh_bond=CLAYFF_OH_BOND if forcefield.upper().startswith('CLAYFF') else None)
        itp_files.append(fname)

    # [ molecules ]: consecutive runs in the atom order.
    mol_of = [None] * len(atoms)
    for name, layer in zip(layer_names, layers):
        for i in layer:
            mol_of[i] = (name, ('layer', name))
    for i in ions:
        mol_of[i] = (atoms[i]['resname'], ('ion', atoms[i].get('molid'), i))
    for i in water:
        mol_of[i] = ('SOL', ('water', atoms[i].get('molid')))
    molecules: List[List] = []
    last_key = None
    for name, key in mol_of:
        if key == last_key:
            continue
        last_key = key
        if molecules and molecules[-1][0] == name and not name.startswith(stem + '_'):
            molecules[-1][1] += 1
        else:
            molecules.append([name, 1])

    top_path = os.path.join(moldir, 'topol.top')
    with open(top_path, 'w', encoding='utf-8') as f:
        f.write(f'; {provenance_string()} — atom-layout topology\n')
        f.write('; The force field, water model and ion set are chosen by -D flags on the\n')
        f.write('; mdp define line (job1.sh), not here:\n')
        f.write(f';   define = -D{watermodel} -D{forcefield} -D{ions_define} ...\n')
        f.write('#include "min.ff/forcefield.itp"\n')
        for fname in itp_files:
            f.write(f'#include "{fname}"\n')
        if ions:
            f.write('#include "min.ff/ions.itp"\n')
        if water:
            f.write(f'#include "min.ff/{_WATER_FILES[wm]}.itp"\n')
        f.write('\n[ system ]\n; Name\n')
        f.write(f'{system_name or stem + " system"}\n\n')
        f.write('[ molecules ]\n; Compound        #mols\n')
        for name, count in molecules:
            f.write(f'{name:<18}{count}\n')
        f.write('\n')

    gro_path = os.path.join(moldir, 'preem.gro')
    write_gro(atoms, Box, gro_path)

    ndx_path = os.path.join(moldir, 'index.ndx')
    groups = write_index(atoms, ndx_path, layer_names, stem, layers, ions, water)

    if copy_min_ff:
        dst = os.path.join(moldir, 'min.ff')
        if os.path.isdir(dst):
            shutil.rmtree(dst)
        shutil.copytree(_min_ff_dir(), dst, ignore=shutil.ignore_patterns('.DS_Store'))

    # job1.sh: groups that exist in index.ndx.
    energy = [g for g in (stem, 'Ion', 'Water') if g in groups]
    comm = layer_names + (['Water_and_ions'] if 'Water_and_ions' in groups else [])
    job = _job_script(I=keyword, J=J, energygrps=' '.join(energy), tcgrps='System',
                      commgrps=' '.join(comm), watermodel=watermodel,
                      forcefield=forcefield, ions=ions_define)
    job_path = os.path.join(out_dir, 'job1.sh')
    with open(job_path, 'w', encoding='utf-8') as f:
        f.write(job)
    scripts = [job_path]
    for s in _RUN_SCRIPTS:
        dst = os.path.join(out_dir, s)
        shutil.copyfile(os.path.join(_TEMPLATES, s), dst)
        scripts.append(dst)
    for s in scripts:
        os.chmod(s, 0o755)

    print(f"write_atom_workflow: wrote {out_dir}/job1.sh and {moldir}/ "
          f"({len(layers)} layer(s) {', '.join(layer_names)}, {len(ions)} ion(s), "
          f"{sum(c for n, c in molecules if n == 'SOL')} water; forcefield={forcefield}, "
          f"watermodel={watermodel}, ions={ions_define})")
    return {'out_dir': out_dir, 'moldir': moldir, 'top': top_path, 'gro': gro_path,
            'ndx': ndx_path, 'itps': [os.path.join(moldir, f) for f in itp_files],
            'scripts': scripts, 'groups': groups, 'molecules': molecules,
            'job': {'I': keyword, 'J': J, 'forcefield': forcefield,
                    'watermodel': watermodel, 'ions': ions_define,
                    'energygrps': ' '.join(energy), 'commgrps': ' '.join(comm)}}
