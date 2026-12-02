"""GROMACS topologies for nucleic acids built with ``atomipy.build_nucleic``.

Works like a small, periodic-aware ``gmx pdb2gmx``: residue building blocks
(atom types, charges, bonds, impropers) are read from a GROMACS force-field
directory (``dna.rtp`` / ``rna.rtp`` + ``.r2b`` / ``.arn``, ``atomtypes.atp``),
then angles, proper dihedrals and 1-4 pairs are generated from the bond graph
following the force field's ``[ bondedtypes ]`` rules. Parameters are left to
grompp (looked up from ``ffbonded.itp`` by atom type), exactly as pdb2gmx does.

The difference to pdb2gmx: with ``periodic=True`` each chain is treated as an
infinite polymer — every residue uses the internal building block and the
last residue's O3' is bonded to the first residue's P through the periodic
boundary, together with all angles / dihedrals / pairs across that link. Run
such systems with ``periodic-molecules = yes`` (and ``pbc = xyz``).

Typical use::

    import atomipy as ap
    atoms, Box = ap.build_nucleic('CGCGAATTCG', periodic=True)       # 10 bp, 1 turn
    ap.write_nucleic_gmx(atoms, Box, 'dna')        # dna.gro/.top/_A.itp ..., bundled amber14sb_OL24
"""
import os
import shutil
from collections import OrderedDict, defaultdict



# ---------------------------------------------------------------------------
# Force-field discovery and parsing
# ---------------------------------------------------------------------------
_BUNDLED_FF_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ffparams')
DEFAULT_FF = 'amber14sb_OL24'


def _ff_search_dirs():
    dirs = [os.getcwd()]
    for env in ('GMXLIB',):
        if os.environ.get(env):
            dirs += os.environ[env].split(os.pathsep)
    if os.environ.get('GMXDATA'):
        dirs.append(os.path.join(os.environ['GMXDATA'], 'top'))
    gmx = shutil.which('gmx') or shutil.which('gmx_mpi')
    if gmx:
        root = os.path.dirname(os.path.dirname(os.path.realpath(gmx)))
        dirs.append(os.path.join(root, 'share', 'gromacs', 'top'))
    dirs.append(_BUNDLED_FF_DIR)  # atomipy ships amber14sb_OL24.ff
    return dirs


def find_ff_dir(ff=DEFAULT_FF):
    """Resolve a force-field name ('amber14sb_OL24', 'amber99sb-ildn.ff') or path.

    Search order: the path itself, the working directory, $GMXLIB, $GMXDATA/top,
    the GROMACS installation's share/gromacs/top, then atomipy's bundled
    ``ffparams`` folder (which contains amber14sb_OL24.ff).
    """
    if os.path.isdir(ff):
        return os.path.abspath(ff)
    name = ff if ff.endswith('.ff') else ff + '.ff'
    for d in _ff_search_dirs():
        cand = os.path.join(d, name)
        if os.path.isdir(cand):
            return os.path.abspath(cand)
    raise FileNotFoundError(
        f"Force field '{ff}' not found in {_ff_search_dirs()}. Pass a path to the .ff "
        "directory, or place it in the working directory / $GMXLIB.")


def _strip(line):
    return line.split(';', 1)[0].strip()


def _parse_rtp(path):
    """Return (bondedtypes, {resname: {'atoms', 'bonds', 'impropers', 'dihedrals'}})."""
    bondedtypes, residues = None, OrderedDict()
    res, section = None, None
    with open(path) as f:
        for raw in f:
            line = _strip(raw)
            if not line:
                continue
            if line.startswith('['):
                tag = line.strip('[] ').strip()
                if tag == 'bondedtypes':
                    res, section = None, 'bondedtypes'
                elif tag in ('atoms', 'bonds', 'impropers', 'dihedrals', 'angles',
                             'exclusions', 'cmap'):
                    section = tag
                else:
                    res, section = tag, None
                    residues[res] = {'atoms': [], 'bonds': [], 'impropers': [], 'dihedrals': []}
                continue
            tok = line.split()
            if section == 'bondedtypes':
                bondedtypes = [int(t) for t in tok]
            elif res is None or section is None:
                continue
            elif section == 'atoms':
                residues[res]['atoms'].append((tok[0], tok[1], float(tok[2])))
            elif section == 'bonds':
                residues[res]['bonds'].append((tok[0], tok[1]))
            elif section == 'impropers':
                residues[res]['impropers'].append((tuple(tok[:4]), ' '.join(tok[4:])))
            elif section == 'dihedrals':
                residues[res]['dihedrals'].append((tuple(tok[:4]), ' '.join(tok[4:])))
    if bondedtypes is None:
        raise ValueError(f'No [ bondedtypes ] in {path}')
    bondedtypes += [1, 3, 1, 0, 0][len(bondedtypes) - 4:] if len(bondedtypes) < 9 else []
    return bondedtypes, residues


def _parse_r2b(path):
    out = {}
    if os.path.exists(path):
        with open(path) as f:
            for raw in f:
                tok = _strip(raw).split()
                if len(tok) == 5:
                    out[tok[0]] = tok[1:]
    return out


def _parse_arn(path):
    out = defaultdict(dict)
    if os.path.exists(path):
        with open(path) as f:
            for raw in f:
                tok = _strip(raw).split()
                if len(tok) == 3:
                    out[tok[0]][tok[1]] = tok[2]
    return out


def _parse_atp(path):
    masses = {}
    with open(path) as f:
        for raw in f:
            tok = _strip(raw).split()
            if len(tok) >= 2:
                masses[tok[0]] = float(tok[1])
    return masses


class _ForceField:
    def __init__(self, ffdir):
        self.dir = ffdir
        self.name = os.path.basename(ffdir)[:-3] if ffdir.endswith('.ff') else ffdir
        self.masses = _parse_atp(os.path.join(ffdir, 'atomtypes.atp'))
        self.blocks, self.r2b, self.arn = {}, {}, {}
        self.bondedtypes = None
        for kind in ('dna', 'rna'):
            rtp = os.path.join(ffdir, kind + '.rtp')
            if not os.path.exists(rtp):
                continue
            bt, blocks = _parse_rtp(rtp)
            self.bondedtypes = self.bondedtypes or bt
            self.blocks.update(blocks)
            self.r2b.update(_parse_r2b(os.path.join(ffdir, kind + '.r2b')))
            for k, v in _parse_arn(os.path.join(ffdir, kind + '.arn')).items():
                self.arn.setdefault(k, {}).update(v)
        if not self.blocks:
            raise FileNotFoundError(f'No dna.rtp / rna.rtp in {ffdir}')

    def block_name(self, base_res, position):
        """position: 0 internal, 1 = 5', 2 = 3', 3 = isolated."""
        if base_res in self.r2b:
            name = self.r2b[base_res][position]
        else:
            name = base_res + ['', '5', '3', 'N'][position]
        if name not in self.blocks:
            raise KeyError(f"Building block '{name}' (for residue {base_res}) not in "
                           f"{self.name} rtp files")
        return name


# ---------------------------------------------------------------------------
# Topology construction
# ---------------------------------------------------------------------------
# Protonated 5'-monophosphate (AMBER terminal_monophosphate.lib): the residue equals the
# internal residue plus OP3 (type OH) and HOP3 (type HO); for DNA, P is 0.0002 e higher.
_P5_EXTRA = [('OP3', 'OH', -0.6210), ('HOP3', 'HO', 0.3129)]
_P5_DNA_DQ_P = 0.0002


def _phosphate5_block(ff, base, pos):
    """Build (name, block) for a 5'-monophosphate residue from the ff's own block."""
    src_name = ff.block_name(base, pos)
    src = ff.blocks[src_name]
    names = [a[0] for a in src['atoms']]
    if 'P' not in names:
        raise KeyError(f"Building block {src_name} has no P; cannot derive a 5'-phosphate")
    dna = base.startswith('D') or src_name.startswith('D')
    atoms_out = []
    for name, atype, q in src['atoms']:
        if name == 'P' and dna:
            q += _P5_DNA_DQ_P
        atoms_out.append((name, atype, q))
        if name in ('O2P', 'OP2'):
            atoms_out += _P5_EXTRA
    if not any(a[0] == 'OP3' for a in atoms_out):
        atoms_out[1:1] = _P5_EXTRA
    for _, atype, _ in _P5_EXTRA:
        if atype not in ff.masses:
            raise KeyError(f"Atom type {atype} (5'-phosphate) not in {ff.name} atomtypes.atp")
    bonds = [b for b in src['bonds'] if not any(x.startswith('-') for x in b)]
    bonds += [('P', 'OP3'), ('OP3', 'HOP3')]
    name = src_name + ('5P' if pos == 0 else 'NP')
    return name, {'atoms': atoms_out, 'bonds': bonds, 'impropers': list(src['impropers']),
                  'dihedrals': list(src['dihedrals'])}


def _base_resname(resname, ff):
    """'DA5' -> 'DA', 'A3' -> 'A', 'DAN' -> 'DA' (only if the stripped name is known)."""
    if resname in ff.r2b:
        return resname
    if resname[-1] in '53N' and resname[:-1] in ff.r2b:
        return resname[:-1]
    if resname in ff.blocks:       # force field without .r2b: use name as is
        return resname
    raise KeyError(f"Residue '{resname}' not known to force field {ff.name}")


def _match_names(names, block, arn_map):
    """Map structure atom names -> rtp atom names (exact, .arn, then prime/digit-insensitive)."""
    rtp_names = [a[0] for a in block['atoms']]
    rtp_set = set(rtp_names)
    mapping, unmatched = {}, []
    for n in names:
        if n in rtp_set:
            mapping[n] = n
        elif arn_map.get(n) in rtp_set:
            mapping[n] = arn_map[n]
        else:
            unmatched.append(n)
    taken = set(mapping.values())

    def norm(s):
        return ''.join(sorted(s.replace("'", '').replace('*', '')))
    for n in unmatched:
        cands = [r for r in rtp_names if r not in taken and norm(r) == norm(n)
                 and r.count("'") == n.count("'")]
        if len(cands) != 1:
            raise KeyError(f"Atom '{n}' has no counterpart in building block")
        mapping[n] = cands[0]
        taken.add(cands[0])
    missing = rtp_set - taken
    if missing:
        raise KeyError(f'Missing atoms {sorted(missing)}')
    return mapping


def _residues(atoms):
    """Ordered residues per chain: {chain: [[atom indices], ...]}."""
    chains = OrderedDict()
    for i, a in enumerate(atoms):
        chain = a.get('chain_id') or str(a.get('molid', 1))
        key = (a.get('resnum', a.get('molid')), a.get('resname'))
        res_list = chains.setdefault(chain, OrderedDict())
        res_list.setdefault(key, []).append(i)
    return OrderedDict((c, list(r.values())) for c, r in chains.items())


def build_chain_topology(atoms, residues, ff, periodic=False):
    """Topology dict for one chain (list of residues = lists of atom indices into ``atoms``)."""
    nres = len(residues)
    order = [i for r in residues for i in r]
    local = {g: k for k, g in enumerate(order)}          # global -> local 0-based
    atom_rows, name_of = [], {}                          # name_of[(res, rtp_name)] = local idx
    res_blocks = []
    arn_all = {}
    for k in ('DNA', 'RNA'):
        arn_all.update(ff.arn.get(k, {}))
    for r_i, res in enumerate(residues):
        resname = atoms[res[0]]['resname']
        base = _base_resname(resname, ff)
        if periodic:
            pos = 0
        elif nres == 1:
            pos = 3
        else:
            pos = 1 if r_i == 0 else 2 if r_i == nres - 1 else 0
        names = [atoms[i].get('fftype') or atoms[i]['type'] for i in res]
        if r_i == 0 and not periodic and ('OP3' in names or 'O3P' in names):
            # 5'-monophosphate: derived from the internal (or, for a single
            # nucleotide, the 3'-terminal) building block of this force field.
            bname, block = _phosphate5_block(ff, base, 2 if nres == 1 else 0)
        else:
            bname = ff.block_name(base, pos)
            block = ff.blocks[bname]
        arn_map = dict(arn_all)
        arn_map.update(ff.arn.get(base, {}))
        try:
            mapping = _match_names(names, block, arn_map)
        except KeyError as e:
            raise KeyError(f"Residue {r_i + 1} ({resname} -> {bname}): {e}") from None
        rtp = {a[0]: a for a in block['atoms']}
        for i, n in zip(res, names):
            rn = mapping[n]
            _, atype, q = rtp[rn]
            name_of[(r_i, rn)] = local[i]
            atom_rows.append(dict(type=atype, resnr=r_i + 1, resname=bname, name=rn, charge=q,
                                  mass=ff.masses.get(atype, 0.0), global_index=i))
        res_blocks.append(block)

    def resolve(r_i, ref):
        if ref[0] in '-+':
            off = -1 if ref[0] == '-' else 1
            r_j = r_i + off
            if periodic:
                r_j %= nres
            elif not 0 <= r_j < nres:
                return None
            return name_of.get((r_j, ref[1:]))
        return name_of.get((r_i, ref))

    bonds = set()
    for r_i, block in enumerate(res_blocks):
        for a, b in block['bonds']:
            i, j = resolve(r_i, a), resolve(r_i, b)
            if i is None or j is None:
                if a[0] in '-+' or b[0] in '-+':
                    continue
                raise KeyError(f'Bond {a}-{b} in residue {r_i + 1} references missing atom')
            bonds.add((min(i, j), max(i, j)))
    if periodic and nres < 3:
        raise ValueError('Periodic chains need at least 3 residues per box')

    btype, atype, dtype, itype, all_dih, nrexcl, hh14, remove_dih = ff.bondedtypes[:8]
    n = len(atom_rows)
    adj = [set() for _ in range(n)]
    for i, j in bonds:
        adj[i].add(j)
        adj[j].add(i)
    is_h = [r['name'].startswith('H') or ff.masses.get(r['type'], 12) < 1.5 for r in atom_rows]

    angles = sorted({(min(i, k), j, max(i, k)) for j in range(n) for i in adj[j] for k in adj[j]
                     if i < k})
    impropers = []
    for r_i, block in enumerate(res_blocks):
        for refs, params in block['impropers']:
            idx = [resolve(r_i, q) for q in refs]
            if None in idx:
                continue
            impropers.append((tuple(idx), params))
    explicit = []
    for r_i, block in enumerate(res_blocks):
        for refs, params in block['dihedrals']:
            idx = [resolve(r_i, q) for q in refs]
            if None not in idx:
                explicit.append((tuple(idx), params))

    by_center = defaultdict(list)
    for j, k in bonds:
        for i in adj[j] - {k}:
            for l in adj[k] - {j}:
                if i != l:
                    by_center[(j, k)].append((i, j, k, l))
    propers = []
    for center, dihs in by_center.items():
        if not all_dih:
            dihs = [min(dihs, key=lambda d: (sum(is_h[x] for x in d), d))]
        propers += dihs
    explicit_set = {_canon(d) for d, _ in explicit}
    improper_centers = {frozenset(d[1:3]) for d, _ in impropers}
    propers = [d for d in propers if _canon(d) not in explicit_set
               and not (remove_dih and frozenset(d[1:3]) in improper_centers)]

    # 1-4 pairs: ends of all generated dihedrals, unless also 1-2 / 1-3 (rings).
    close = set(bonds) | {(min(i, k), max(i, k)) for i, _, k in angles}
    pairs = set()
    for i, _, _, l in [d for d in _iter_values(by_center)] + [d for d, _ in explicit]:
        p = (min(i, l), max(i, l))
        if p in close or (not hh14 and is_h[i] and is_h[l]):
            continue
        pairs.add(p)

    return dict(atoms=atom_rows, bonds=sorted(bonds), pairs=sorted(pairs), angles=angles,
                propers=sorted({_canon(d) for d in propers}), explicit=explicit,
                impropers=impropers, nrexcl=nrexcl,
                functypes=dict(bond=btype, angle=atype, dihedral=dtype, improper=itype))


def _iter_values(by_center):
    for dihs in by_center.values():
        yield from dihs


def _canon(d):
    return d if (d[1], d[0]) < (d[2], d[3]) else tuple(reversed(d))


# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------
def _write_itp(top, path, molname, ff_name, periodic, type_map=None):
    ft = top['functypes']
    type_map = type_map or {}
    q_tot = sum(a['charge'] for a in top['atoms'])
    with open(path, 'w') as f:
        f.write(f'; Nucleic-acid topology written by atomipy (force field {ff_name})\n')
        if periodic:
            f.write('; PERIODIC molecule: bonded across the z boundary -> use '
                    'periodic-molecules = yes\n')
        f.write(f'; total charge {q_tot:.4f}\n\n')
        f.write(f"[ moleculetype ]\n; name  nrexcl\n{molname}  {top['nrexcl']}\n\n")
        f.write('[ atoms ]\n;   nr  type  resnr  residue  atom   cgnr    charge      mass\n')
        qsum = 0.0
        for k, a in enumerate(top['atoms'], 1):
            qsum += a['charge']
            f.write(f"{k:6d} {type_map.get(a['type'], a['type']):>5s} {a['resnr']:6d} {a['resname']:>6s} {a['name']:>6s} "
                    f"{k:6d} {a['charge']:10.5f} {a['mass']:9.4f}   ; qtot {qsum:.4f}\n")

        def block(title, rows, func, extra=None):
            if not rows:
                return
            f.write(f'\n[ {title} ]\n')
            for r in rows:
                idx = r if extra is None else r[0]
                tail = '' if extra is None else (' ' + r[1] if r[1] else '')
                f.write(' '.join(f'{i + 1:6d}' for i in idx) + f' {func:4d}{tail}\n')

        block('bonds', top['bonds'], ft['bond'])
        block('pairs', top['pairs'], 1)
        block('angles', top['angles'], ft['angle'])
        block('dihedrals', top['propers'], ft['dihedral'])
        block('dihedrals', top['explicit'], ft['dihedral'], extra=True)
        block('dihedrals', top['impropers'], ft['improper'], extra=True)


def _write_gro(atoms, order_rows, Box, path, title):
    with open(path, 'w') as f:
        f.write(title + '\n')
        f.write(f'{len(order_rows)}\n')
        for k, (a, row) in enumerate(order_rows, 1):
            f.write(f"{row['resnr'] % 100000:5d}{row['resname'][:5]:<5s}{row['name'][:5]:>5s}"
                    f"{k % 100000:5d}{a['x'] / 10:8.3f}{a['y'] / 10:8.3f}{a['z'] / 10:8.3f}\n")
        f.write(''.join(f'{v / 10:10.5f}' for v in Box[:3]) + '\n')


def write_nucleic_itp(atoms, file_path, ff=DEFAULT_FF, periodic=False, molname=None,
                      chain=None):
    """Write a GROMACS .itp for one nucleic-acid chain (or all chains as one molecule).

    Parameters
    ----------
    atoms : list of dict
        Output of ``build_nucleic`` (or any atoms with ``resname``, ``resnum``,
        ``chain_id`` and PDB-v3/AMBER atom names in ``type``/``fftype``).
    file_path : str
        Output .itp path.
    ff : str
        Force-field name or path to its ``.ff`` directory (must contain dna.rtp and/or
        rna.rtp), e.g. 'amber14sb_OL24' (default, bundled with atomipy),
        'amber14sb_parmbsc1', 'amber99sb-ildn' (outdated for nucleic acids).
    periodic : bool
        Treat each chain as an infinite polymer bonded across the periodic boundary.
    molname : str, optional
        [ moleculetype ] name (default: 'NA_<chain>').
    chain : str, optional
        Write only this chain (default: the first chain).

    Returns
    -------
    dict
        The chain topology (atoms rows incl. ``global_index``, bonds, pairs, ...).
    """
    ffobj = _ForceField(find_ff_dir(ff))
    chains = _residues(atoms)
    cid = chain if chain is not None else next(iter(chains))
    top = build_chain_topology(atoms, chains[cid], ffobj, periodic=periodic)
    _write_itp(top, file_path, molname or f'NA_{cid}', ffobj.name, periodic)
    return top


def write_nucleic_gmx(atoms, Box, prefix, ff=DEFAULT_FF, periodic=None, water=None,
                      verbose=True):
    """Write ``<prefix>.gro``, ``<prefix>.top`` and one ``<prefix>_<chain>.itp`` per chain.

    Atom names in the .gro follow the force field's rtp names, in the same order as
    the .itp files, so ``gmx grompp`` runs without name-mismatch warnings.

    Parameters
    ----------
    atoms, Box :
        Output of ``build_nucleic``.
    prefix : str
        Output path prefix.
    ff : str
        GROMACS force-field name or ``.ff`` path (see ``write_nucleic_itp``).
    periodic : bool, optional
        Periodic (infinite) chains. Default: auto-detect from the structure
        (no 5'/3' terminal residues and an O3'-P bond across the box).
    water : str, optional
        Water model to ``#include`` (e.g. 'tip3p'), for later solvation.

    Returns
    -------
    dict
        {'gro', 'top', 'itp': [...], 'charge': net charge, 'periodic': bool}
    """
    ffdir = find_ff_dir(ff)
    ffobj = _ForceField(ffdir)
    if periodic is None:
        periodic = _looks_periodic(atoms)
    chains = _residues(atoms)
    itps, molecules, rows_all, q_tot = [], [], [], 0.0
    out_dir = os.path.dirname(os.path.abspath(prefix))
    base = os.path.basename(prefix)
    for cid, residues in chains.items():
        top = build_chain_topology(atoms, residues, ffobj, periodic=periodic)
        molname = f'NA_{cid}'
        itp = os.path.join(out_dir, f'{base}_{cid}.itp')
        _write_itp(top, itp, molname, ffobj.name, periodic)
        itps.append(itp)
        molecules.append(molname)
        rows_all += [(atoms[r['global_index']], r) for r in top['atoms']]
        q_tot += sum(r['charge'] for r in top['atoms'])
    gro = os.path.join(out_dir, base + '.gro')
    _write_gro(atoms, rows_all, Box, gro, f'Nucleic acid built by atomipy ({ffobj.name}'
               f"{', periodic' if periodic else ''})")
    topf = os.path.join(out_dir, base + '.top')
    ff_prefix = _include_prefix(ffdir, out_dir)
    with open(topf, 'w') as f:
        f.write('; GROMACS topology written by atomipy.write_nucleic_gmx\n')
        if periodic:
            f.write('; Chains are bonded across the periodic boundary: '
                    'set periodic-molecules = yes in the .mdp\n')
        f.write(f'#include "{ff_prefix}/forcefield.itp"\n\n')
        for itp in itps:
            f.write(f'#include "{os.path.basename(itp)}"\n')
        if water:
            f.write(f'\n#include "{ff_prefix}/{water}.itp"\n')
            f.write(f'#include "{ff_prefix}/ions.itp"\n')
        f.write('\n[ system ]\nNucleic acid\n\n[ molecules ]\n')
        for m in molecules:
            f.write(f'{m}  1\n')
    if verbose:
        print(f"Wrote {gro}, {topf} and {len(itps)} itp file(s); force field {ffobj.name}, "
              f"net charge {q_tot:+.3f}{', periodic chains' if periodic else ''}")
    return dict(gro=gro, top=topf, itp=itps, charge=q_tot, periodic=periodic)


_BONDED_NTYPES = {'bondtypes': 2, 'constrainttypes': 2, 'angletypes': 3, 'dihedraltypes': 4}


def _read_atomtype_rows(path):
    """{name: [tokens]} for every [ atomtypes ] row of an ffnonbonded.itp (ifdef-agnostic)."""
    rows, sec = {}, None
    for line in open(path):
        s = line.split(';')[0].strip()
        if not s or s.startswith('#'):
            continue
        if s.startswith('['):
            sec = s.strip('[] ').lower()
            continue
        if sec == 'atomtypes':
            tok = s.split()
            rows.setdefault(tok[0], tok)
    return rows


def write_nucleic_merge_files(atoms, out_dir, prefix='nucleic', ff=DEFAULT_FF, periodic=None,
                              avoid_ff=None, verbose=True):
    """Write nucleic-acid topology pieces that can be merged with other force fields.

    ``write_nucleic_gmx`` produces a stand-alone .top that ``#include``s the whole
    AMBER force field (with its own ``[ defaults ]``). To combine a duplex with a
    mineral (MINFF/CLAYFF) or organic (GAFF) system in ONE .top, this writes instead:

    * ``<prefix>_types.itp`` -- ``[ atomtypes ]`` for just the AMBER types the chains use,
      followed by the matching ``[ bondtypes ]/[ angletypes ]/[ dihedraltypes ]`` rows,
      restricted to those types. AMBER type names that collide with the ones in
      ``avoid_ff`` (e.g. ``H`` and ``O`` exist in both AMBER and min.ff, with different
      parameters) are renamed ``<name>_na`` consistently in all of these tables and in
      the molecule .itp files, so the two parameter sets never override each other.
      No ``[ defaults ]`` is written: both AMBER and MINFF use comb-rule 2 / sigma-epsilon,
      so the merged .top's single AMBER-style ``[ defaults ]`` serves both.
    * ``<prefix>_<chain>.itp`` -- the molecule topology of each chain (types renamed).

    Parameters
    ----------
    atoms : list of dict
        Output of ``build_nucleic``.
    out_dir : str
        Directory for the files.
    ff : str
        Nucleic-acid force field (default the bundled OL24).
    avoid_ff : str, optional
        Name or path of the other force field whose atomtype names must not clash
        (default: atomipy's bundled ``min.ff``).

    Returns
    -------
    dict
        ``{'types': <file name>, 'itps': [<file names>], 'molnames': [...], 'rename': {...},
        'periodic': bool, 'charge': float, 'rows': [(atom, row), ...], 'resnames': [...]}`` (file names are
        relative to ``out_dir``; ``rows`` pairs each input atom with its topology row in
        .itp order, for writing a matching .gro).
    """
    ffdir = find_ff_dir(ff)
    ffobj = _ForceField(ffdir)
    if periodic is None:
        periodic = _looks_periodic(atoms)
    os.makedirs(out_dir, exist_ok=True)
    chains = _residues(atoms)
    tops, used = {}, set()
    for cid, residues in chains.items():
        top = build_chain_topology(atoms, residues, ffobj, periodic=periodic)
        tops[cid] = top
        used |= {a['type'] for a in top['atoms']}

    other_dir = (find_ff_dir(avoid_ff) if avoid_ff
                 else os.path.join(_BUNDLED_FF_DIR, 'min.ff'))
    other = set(_read_atomtype_rows(os.path.join(other_dir, 'ffnonbonded.itp')))
    rename = {t: t + '_na' for t in sorted(used) if t in other}

    nb_rows = _read_atomtype_rows(os.path.join(ffdir, 'ffnonbonded.itp'))
    missing = sorted(t for t in used if t not in nb_rows)
    if missing:
        raise ValueError(f'atom types not found in {ffobj.name}/ffnonbonded.itp: {missing}')

    keep = set(used) | {'X'}
    types_name = f'{prefix}_types.itp'
    with open(os.path.join(out_dir, types_name), 'w') as f:
        f.write(f'; {ffobj.name} atom/bonded types used by the nucleic-acid chains, for merging\n')
        f.write('; (defaults section deliberately omitted; clashing AMBER type names renamed: '
                + (', '.join(f'{k}->{v}' for k, v in rename.items()) or 'none') + ')\n')
        f.write('[ atomtypes ]\n; name  at.num  mass  charge  ptype  sigma  epsilon\n')
        for t in sorted(used):
            tok = list(nb_rows[t])
            tok[0] = rename.get(t, t)
            f.write('  '.join(tok) + '\n')
        sec, ntypes, header = None, 0, None
        for line in open(os.path.join(ffdir, 'ffbonded.itp')):
            s = line.split(';')[0].strip()
            if s.startswith('['):
                sec = s.strip('[] ').lower()
                ntypes = _BONDED_NTYPES.get(sec, 0)
                if ntypes:
                    f.write('\n' + line.rstrip() + '\n')
                continue
            if not ntypes or not s or s.startswith('#'):
                continue
            tok = s.split()
            if not all(t in keep for t in tok[:ntypes]):
                continue
            tok[:ntypes] = [rename.get(t, t) for t in tok[:ntypes]]
            f.write('  '.join(tok) + '\n')

    itps, molnames, rows_all, q_tot = [], [], [], 0.0
    for cid, top in tops.items():
        name = f'{prefix}_{cid}.itp'
        molname = f'NA_{cid}'
        _write_itp(top, os.path.join(out_dir, name), molname, ffobj.name, periodic,
                   type_map=rename)
        itps.append(name)
        molnames.append(molname)
        rows_all += [(atoms[r['global_index']], r) for r in top['atoms']]
        q_tot += sum(r['charge'] for r in top['atoms'])
    if verbose:
        print(f"write_nucleic_merge_files: {len(itps)} chain(s), {len(used)} atom types "
              f"({len(rename)} renamed), net charge {q_tot:+.3f}"
              f"{', periodic chains' if periodic else ''}")
    resnames = sorted({r['resname'] for _, r in rows_all})
    return dict(types=types_name, itps=itps, molnames=molnames, rename=rename,
                periodic=periodic, charge=q_tot, rows=rows_all, resnames=resnames)


def _include_prefix(ffdir, out_dir):
    """'<name>.ff' if grompp can find the force field by itself (next to the .top, in
    $GMXLIB or the GROMACS data dir), otherwise the absolute path of the .ff folder."""
    parent = os.path.realpath(os.path.dirname(ffdir))
    grompp_dirs = [out_dir] + [d for d in _ff_search_dirs()[1:]
                               if os.path.realpath(d) != os.path.realpath(_BUNDLED_FF_DIR)]
    if any(os.path.realpath(d) == parent for d in grompp_dirs):
        return os.path.basename(ffdir)
    return ffdir


def _looks_periodic(atoms):
    """True if no chain has 5'/3' terminal hydroxyls (as built by periodic=True)."""
    return not any((a.get('fftype') or a.get('type')) in ("HO5'", "HO3'", 'H5T', 'H3T')
                   for a in atoms)
