<!--
Reply for the GROMACS 2027 beta announcement thread:
https://gromacs.bioexcel.eu/t/gromacs-2027-beta-release-available/13962

Before posting:
- Point 3: replace #XXXX with the number of the CRYST1 work item, or delete point 3 if you do not file it.
  (GITLAB_ISSUE_CRYST1_ZERO_BOX.md)
- Point 4: adjust the wording depending on whether min.ff was meant to ship.
- Check the platform line at the end.
-->

Thanks for the beta! I tested the new `gmx x2top` MINFF support (`-ff min`) on clay mineral systems and have four things to report.

**1. The output is correct, but x2top is slow for large systems.**
The topologies match my reference builds, including `-smear`. However, the beta still finds bonds by checking every pair of atoms, so run time grows quadratically with system size. On kaolinite supercells:

| atoms | 2027-beta | with !6550 |
|---|---|---|
| 3,264 | 43 s | 0.10 s |
| 11,900 | 567 s | 0.36 s |
| 44,064 | (not run) | 1.3 s |

Clay simulation cells are often 10k to 100k atoms, so this matters for the people the new feature is meant for. MR !6550 (https://gitlab.com/gromacs/gromacs/-/merge_requests/6550) replaces the pair loop with a neighbor search and removes two other quadratic steps. The output is identical apart from the header. It currently targets `main`, and I would be glad if it could be considered for 2027.

**2. The default `-ktH` with `-ff min` is wrong.** It is 110, which is the equilibrium angle in degrees, while the MINFF M-O-H force constant is 125.52 kJ/mol/rad^2 (50.208 for Mg). Work item: https://gitlab.com/gromacs/gromacs/-/work_items/5850, fix: https://gitlab.com/gromacs/gromacs/-/merge_requests/6585 (targeting `release-2027`).

**3. A PDB box regression.** If a PDB file's `CRYST1` line has a space group other than `P 1` (for example `P 21 21 21` or `C 1`), or the space group is missing or right-aligned, the box is now read as all zeros without any warning. In 2026.4 the cell was read. I have reported this as #XXXX.

**4. A small documentation point.** The x2top release note says the MINFF force field directory `min.ff` is not distributed with GROMACS. However, `share/top/min.ff` is in the beta source and gets installed with the rest of `share/top`, so either the note or the packaging should change.

Tested on macOS (Apple Silicon), CPU-only build from the v2027-beta tag.
