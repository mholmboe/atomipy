# Generating MINFF topologies for GROMACS from kaolinite.pdb

There are four ways to get a basic [MINFF](https://github.com/mholmboe/minff) topology (`.itp`/`.top`) for GROMACS from a crystal structure such as `kaolinite.pdb`. All of them assign MINFF atom types and charges from each atom's coordination environment, so the structure must be complete (all H atoms present) and have the correct periodic cell, since bonds across the box boundaries must be found.

## 1. The atom library (MATLAB)

[atom](https://github.com/mholmboe/atom) is the original MATLAB library.

```matlab
[atom, Box_dim] = import_atom('kaolinite.pdb');   % structure and cell
atom = minff_atom(atom, Box_dim);                 % MINFF atom types and charges
write_atom_itp(atom, Box_dim, 'kaolinite.itp', 1.25, 2.25, 'minff');  % max bond to H, other bonds (Å)
write_atom_gro(atom, Box_dim, 'kaolinite.gro');   % matching coordinates
```

## 2. atomipy (Python)

[atomipy](https://github.com/mholmboe/atomipy) is a Python version of the atom library.

```python
import atomipy as ap

atoms, cell = ap.import_pdb("kaolinite.pdb")
atoms = ap.minff(atoms, Box=cell, log=True)       # MINFF atom types and charges
ap.write_itp(atoms, Box=cell, file_path="kaolinite.itp")
ap.write_gro(atoms, Box=cell, file_path="kaolinite.gro")
```

The same atoms can also be written as LAMMPS (`ap.write_lmp`) or PSF (`ap.write_psf`) topologies.

## 3. www.atomipy.io (no installation)

[www.atomipy.io](https://www.atomipy.io) is an online system and topology builder that runs atomipy. Upload `kaolinite.pdb` (or pick a mineral from the library), add a force field step with MINFF, and download the `.itp`/`.top` and `.gro` files. The same workflow can also build supercells and slabs, solvate them, add ions, and run short GROMACS simulations.

## 4. gmx x2top (GROMACS 2027 and later)

From GROMACS 2027, `gmx x2top` has a MINFF mode with the `min.ff` force field directory:

```bash
gmx x2top -f kaolinite.pdb -ff min -name KAO -o kaolinite.top
```

`-pbc` is on by default, so bonds across the cell boundaries are found from the `CRYST1` line. Use space group `P 1` in that line, since the 2027 PDB reader currently ignores the cell for other space groups. The force constants follow MINFF (500 kJ/mol/rad² for angles, 125.52 for M-O-H angles). For minerals where Mg is the only metal with hydroxyl groups (brucite, talc, hectorite), add `-ktH 50.208`. A custom atom-name-to-type table can be written with atomipy (`ap.write_n2t(atoms, Box=cell, n2t_file="minff.n2t")`) and placed in the force field directory.

## Citation

If you use MINFF, please cite: Holmboe, M.; Lavauzelle, N.; Swai, R. E. MINFF: A Family of Classical Force Fields for Minerals with Tunable Angle Terms. *arXiv preprint* 2026, [doi:10.48550/arXiv.2610.18220](https://doi.org/10.48550/arXiv.2610.18220).
