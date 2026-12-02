"""Example: 12-bp B-DNA duplex adsorbed on a MINFF pyrophyllite slab, as ONE merged
GROMACS topology (mineral MINFF + DNA OL24).

Usage:
    python scripts/run_dna_on_slab.py <outdir> [spce|opc3|tip3p]

Writes <outdir>/sys.top, sys.gro, dna_types.itp and dna_<chain>.itp. The system is dry:
solvate and neutralise it with GROMACS (the .top already defines the water and ion sets):

    gmx solvate -cp sys.gro -cs spc216.gro -p sys.top -o solv.gro
    gmx grompp -f ions.mdp -c solv.gro -p sys.top -o ions.tpr -maxwarn 1
    gmx genion -s ions.tpr -p sys.top -o ion.gro -pname NA -nname CL -neutral

Use `periodic-molecules = yes` and `include = -I<atomipy>/ffparams` in the .mdp, because the
slab is bonded across the periodic box. Validated with SPC/E, OPC3 and TIP3P (EM, NVT, NPT).
Only a neutral MINFF slab has been tested; CLAYFF and charged minerals are unproven.
"""
import os, sys, numpy as np
import atomipy as ap
from atomipy.nucleic_top import write_nucleic_merge_files
from atomipy.merge_top import write_merged_top, merge_top

out = sys.argv[1] if len(sys.argv) > 1 else 'dna_on_slab'
WATER = sys.argv[2] if len(sys.argv) > 2 else 'spce'   # spce | opc3 | tip3p
os.makedirs(out, exist_ok=True)
REPO = os.path.dirname(os.path.dirname(ap.__file__))

# ---- mineral slab (10 x 6 cells of pyrophyllite), layer made finite in z -------------
a, b = ap.import_pdb(os.path.join(REPO, 'Pyrophyllite_GII_0.071.pdb'))
slab, bx, cell = ap.replicate_system(a, b, [10, 6, 1])
slab = ap.minff(slab, bx)
slab = slab[0] if isinstance(slab, tuple) else slab
Lz = 62.0
cell = [float(cell[0]), float(cell[1]), Lz, 90.0, 90.0, float(cell[5])]
zs = [x['z'] for x in slab]
dz = 14.0 - min(zs)
for x in slab:
    x['z'] += dz
slab_top = max(x['z'] for x in slab)

# ---- DNA duplex, axis rotated from z to x, placed above the slab ---------------------
seq = 'CGCGAATTCGCG'
dna, dbox = ap.build_nucleic(seq, kind='dna', form='B', double_stranded=True,
                             periodic=False, verbose=False)
X = np.array([[x['x'], x['y'], x['z']] for x in dna])
X -= X.mean(axis=0)
X = np.c_[X[:, 2], X[:, 1], -X[:, 0]]            # rotate about y by 90 deg (z-axis -> x)
cx = 0.5 * (cell[0] + 0.0)
cy = 0.5 * cell[1]
X[:, 0] += cx
X[:, 1] += cy
X[:, 2] += slab_top + 4.0 - X[:, 2].min()
for x, p in zip(dna, X):
    x['x'], x['y'], x['z'] = map(float, p)
S = np.array([[x['x'], x['y'], x['z']] for x in slab])
d = np.min(np.linalg.norm(X[:, None, :] - S[None, ::7, :], axis=2))
print(f'DNA {len(dna)} atoms, span x {np.ptp(X[:,0]):.1f} y {np.ptp(X[:,1]):.1f} '
      f'z {np.ptp(X[:,2]):.1f} A; slab top z {slab_top:.1f}; DNA zmax {X[:,2].max():.1f}')

# ---- nucleic merge files (renamed AMBER types + chains) ------------------------------
nuc = write_nucleic_merge_files(dna, out, prefix='dna', ff='amber14sb_OL24')
print('renamed types:', nuc['rename'], ' net DNA charge', round(nuc['charge'], 3))

# ---- merged atom list: mineral first, then the chains in .itp order ------------------
atoms_m, itp_m, box_m = merge_top({'atoms': slab, 'itp': None, 'box': cell}, output_box=cell)
mol_min = itp_m['_original_itps'][0]['moleculetype']['moleculetype'][0]
nmol = max(a['molid'] for a in atoms_m)
rows_by_chain = {}
for atom, row in nuc['rows']:
    rows_by_chain.setdefault(atom['chain_id'], []).append((atom, row))
mol_counts = [(mol_min, 1)]
for k, (cid, rows) in enumerate(rows_by_chain.items(), 1):
    for atom, row in rows:
        atoms_m.append(dict(molid=nmol + k, index=len(atoms_m) + 1, resname=row['resname'],
                            x=atom['x'], y=atom['y'], z=atom['z'], element=atom['element'],
                            type=row['name'], fftype=row['type'], charge=row['charge'],
                            resnum=row['resnr'], neigh=[], bonds=[], angles=[]))
    mol_counts.append((f'NA_{cid}', 1))
print('molecules:', mol_counts, 'atoms', len(atoms_m))

top = os.path.join(out, 'sys.top')
gro = os.path.join(out, 'sys.gro')
write_merged_top(atoms_m, itp_m, box_m, top, gro, mineral_ff='minff', minff_variant='MINFF_k500',
                 nucleic=nuc)   # [ molecules ] is auto-detected: MIN, NA_A, NA_B

# ---- add SPC/E water + ion definitions (solvate / genion append the molecules) -------
txt = open(top).read()
txt = txt.replace('#include "min.ff/ffnonbonded.itp"',
                  f'#define {WATER.upper()}\n#define {WATER.upper()}_HFE_LM\n#include "min.ff/ffnonbonded.itp"', 1)
txt = txt.replace('[ system ]', f'; Water / ions\n#include "min.ff/{WATER}.itp"\n'
                  '#include "min.ff/ions.itp"\n\n[ system ]', 1)
open(top, 'w').write(txt)
print('wrote', top)
