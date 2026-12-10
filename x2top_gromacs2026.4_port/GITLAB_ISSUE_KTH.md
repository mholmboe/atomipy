<!--
DRAFT, not posted. Post this first, then use its number in GITLAB_MR_KTH_FIX.md ("Fixes #NNNN").
Design A: single -ktH, default 125.52. Agreed with the MINFF project.
Citations come from the MINFF project; check the papers before posting.
-->

**Title:** x2top -ff min: default -ktH is 110, but the MINFF M-O-H force constant is 125.52

## Summary

In the 2027 beta, `gmx x2top -ff min` uses 110 as the default for `-ktH`, the force constant for angles
involving hydrogen. The MINFF M-O-H angle term has theta0 = 110 degrees and k = 15 kcal/mol/rad^2 for Al,
Si, Fe and Ca, and 6 kcal/mol/rad^2 for Mg (Pouvreau et al., J. Phys. Chem. C 2017, 121, 14757 and 2019,
123, 11628; Cygan et al. 2021, SI Table S2). In GROMACS units that is 125.52 and 50.208 kJ/mol/rad^2. So 110
looks like the equilibrium angle in the force-constant slot: the angles come out about 12% too soft for Al,
Si, Fe and Ca and about 2.2 times too stiff for Mg, without any warning.

## Steps to reproduce

    gmx x2top -f kaolinite.pdb -ff min -pbc -o kaolinite.top

All 16 angles with an H in the 34-atom kaolinite cell are written with k = `110.00`, for example
`109.14  110.00`. The reference value is 125.52.

## Expected

125.52 as the default of `-ktH`, and `-ktH 50.208` for minerals where Mg is the only metal with hydroxyl
groups (brucite, talc, hectorite).

## Notes

- Introduced with the MINFF mode in `b6a04790c8`. Present in v2027-beta (7fd5363022) and `release-2027`.
- One `-ktH` value cannot be right for both metals in a sheet that has hydroxyl groups with Mg and another
  metal (montmorillonite, muscovite). That is a possible follow-up, not part of the fix.
- A fix with updated test reference data is ready, see the MR.
- `-kt` is fine: it defaults to 500 with `-ff min`, but `gmx x2top -h` shows the generic 400. The MR adds
  a note to the help text.
