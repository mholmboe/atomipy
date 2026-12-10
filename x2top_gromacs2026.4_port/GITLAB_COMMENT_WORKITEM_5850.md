<!--
DRAFT, not posted. Comment for work item #5850 (https://gitlab.com/gromacs/gromacs/-/work_items/5850), after !6585 was merged.
Citations come from the MINFF project; check the papers before posting.
-->

The fix was merged in !6585. For the record, the reference values and the remaining limitation:

| metal | k (kcal/mol/rad^2) | k (kJ/mol/rad^2) |
|---|---|---|
| Al, Si, Fe, Ca | 15 | 125.52 |
| Mg | 6 | 50.208 |

(Pouvreau et al., J. Phys. Chem. C 2017, 121, 14757 and 2019, 123, 11628; Cygan et al. 2021, SI Table S2.) `-ktH` now defaults to 125.52; use `-ktH 50.208` for minerals where Mg is the only metal with hydroxyl groups (brucite, talc, hectorite). Checked by hand on kaolinite (16 angles with H: 110.00 before, 125.52 now) and brucite with `-ktH 50.208` (54 angles: 50.21).

Known limitation: `-ktH` is one value for all angles with hydrogen, so it is wrong by a factor of 2.5 for the M-O-H angles of one metal in sheets with hydroxyl groups on both Mg and another metal (7 of the 45 shipped MINFF mineral topologies, for example montmorillonite and muscovite; 3 to 17% of their M-O-H angles). Leaving the M-O-H angles unparameterized, so that grompp takes the per-metal values from `ffbonded.itp`, would remove it. I can open a separate work item for that if there is interest.
