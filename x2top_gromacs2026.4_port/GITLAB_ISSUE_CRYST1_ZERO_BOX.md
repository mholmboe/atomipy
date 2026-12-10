**Title:** PDB reader returns an all-zero box for CRYST1 lines with a space group other than "P 1" (regression since 2026.4, present in 2027-beta)

## Summary

Since 1cdf05ddda ("Ignore box of size 1 Angstrom in PDB files", fixes #4645,
#5679), `read_cryst1()` in `src/gromacs/fileio/pdbio.cpp` only fills in the box
when the space group in columns 56-66 is recognised as `P 1` or `P 21 1 1`.
For every other `CRYST1` line the box is left as all zeros. In 2026.4 the cell
dimensions from the same lines were read. This is in the 2027 beta
(v2027-beta, 7fd5363022), on `release-2027` and on `main`.

## Steps to reproduce

Take any PDB with a `CRYST1` line and a few atoms, change only the space group
field, and run `gmx editconf -f x.pdb -o x.gro`. The box printed on the last
line of `x.gro`:

| CRYST1 space group field          | 2026.4 | 2027-beta / main |
|-----------------------------------|--------|------------------|
| `P 1           1`                 | cell   | cell             |
| `P1` starting in column 56        | cell   | cell             |
| `P1` right-aligned, ends the line | cell   | all zeros        |
| missing or blank                  | cell   | all zeros        |
| `P 21 21 21`, `C 1 2 1`, `P 1 21 1`, `P 65 2 2` | cell | all zeros |

Example:

    CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 21 21 21    4

gives `4.00000 5.00000 6.00000` with 2026.4 and `0.00000 0.00000 0.00000`
with 2027-beta.

No warning is printed, so the box is lost silently and only shows up later.
For example, `gmx x2top -pbc` on a one-cell kaolinite PDB with its literature
space group `C 1` fails with "Could only find a forcefield type for 26 out of
34 atoms". The bonds across the periodic boundary are no longer found. The same
file with `P 1` works.

## Expected

I am not sure what the intent was. The commit aimed at ignoring 1x1x1 Angstrom
boxes from NMR structures, but the new condition
`pbcTypeFile != PbcType::Unset && pbcTypeFile != PbcType::No` also drops the
cell for every space group that is not P1. That covers most crystal structures
and files written with `P1` right-aligned.

If dropping the box for non-P1 groups is intended, it should at least come with
a warning and a release note. If it is not, one possible fix is to keep setting
the box whenever `pbcTypeFile != PbcType::No`, leaving `pbcType` as `Unset` as
it is now. I have not tested that change.

## Version

GROMACS 2027-beta (7fd5363022), also `release-2027` and `main` at bc88adaf4e.
Not present in 2026.4.
