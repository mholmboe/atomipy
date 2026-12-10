# Two MRs against release-2027 + note to the developers

Local branches in ~/gromacs-contrib/gromacs-rebase083 (not pushed):

- `minff-data-fixes`: 2 commits, share/top/min.ff only
- `x2top-noparam-n2t`: 3 commits, x2top code, help text and docs

Both are based on release-2027, are independent of each other and of !6589.
Target branch: release-2027. Milestone: 2027.rc (same as !6589).

Push commands (when you are ready):

```bash
cd ~/gromacs-contrib/gromacs-rebase083
git push origin minff-data-fixes
git push origin x2top-noparam-n2t
```

---

## MR 1 — title

min.ff: fix the Mg-O-H angle constant, add the H-Oalhh-H angle and list Mgo before Mgh

## MR 1 — description

Three data fixes to the MINFF force field that is new in 2027. The Mg-O-H angle types had the Al/Si/Fe value (125.52 kJ/mol/rad^2) instead of the MINFF value for Mg (50.208). The edge Al-OH2 groups (Oalhh) had no H-O-H angle type, so grompp failed when the angle was written without parameters; it now has the SPC/SPC-E water bend (109.47 deg, 383.0). In atomname2type.n2t, Mgo and Mgh match the same neighbors, so the first entry always wins; listing Mgo first gives the common Mg-substituted clays (e.g. montmorillonite) and forsterite an integer total charge, while Mg-only minerals such as talc and brucite need a mineral-specific table with `x2top -n2t`, as the file already says.

---

## MR 2 — title

x2top: fix -noparam with -ff min, make -n2t an input file and update the help

## MR 2 — description

Fixes and cleanup in x2top for 2027. With `-ff min`, `-noparam` wrote all angles with a force constant of zero, which grompp accepts silently. It now leaves out only the parameters of the angles with hydrogen, so grompp takes them from the force field (e.g. Al-O-H and Mg-O-H in the same sheet); the other MINFF angles have no generic angle types and keep the measured angle. The new `-n2t` option is now an optional input file (new file type .n2t) instead of a string, before it is in a release. The help now explains how the n2t table is used (first equal match wins), the outdated known issue on periodic boundary conditions is removed, and the final warning is printed once instead of twice. The MINFF tests now use the min.ff in share/top instead of a reduced copy in the test data.

---

## Note to the developers

Post as a comment on !6589, or on the new MRs once they are open.

> Hi Lukas and Mark, while testing the 2027 beta on clay minerals we found a few MINFF issues that I think should be fixed before 2027.0: a wrong Mg-O-H constant in the shipped min.ff, `-noparam` writing zero angle force constants without a warning, and Mg typing that gave non-integer charges. I have opened two small MRs against release-2027, one with only min.ff data and one for x2top. The x2top one also turns the new `-n2t` into an input file option while it is still unreleased. If you would rather have any of it in main, just say so and I will retarget it. Details are in the work item.

---
## Work item

Title: x2top/MINFF: issues found when testing the 2027 beta on clay minerals

Background for !6613 (min.ff data) and !6614 (x2top), which should be merged together.

1. **Mg-O-H angle constant.** min.ff had 125.52 kJ/mol/rad^2 for Mg-O-H and Mg-Ohmg-H. MINFF uses 50.208 (6 kcal/mol/rad^2, Pouvreau et al., J. Phys. Chem. C 2017, brucite), as in the MINFF parameter files.
2. **H-Oalhh-H.** The edge Al-OH2 oxygen (Oalhh) has the water-oxygen charge but had no H-O-H angle type. Added: 109.47 deg, 383.0 kJ/mol/rad^2, the SPC/SPC-E water bend (45.7696 kcal/mol/rad^2, Cygan et al. 2021, SI Table S2), treating the edge Al-OH2 group as a water molecule coordinated to Al. This value is transferred from water, not fitted to the edge site.
3. **Ties in the n2t table.** x2top picks the entry with the best neighbor-element match and, for equal matches, the first one. Reference bond lengths only decide bonding. In the general min.ff table, Mgo/Mgh, Feo2/Feo3, Fet2/Fet3, Fee2/Fee3, H/He and several Ob/Obt/Oh/Op entries tie. Results with the 2027 beta (qtot):

   | system | Mgh first (beta) | Mgo first (!6613) | mineral-specific `-n2t` |
   |---|---|---|---|
   | montmorillonite platelet | -23.02 | **-28** | – |
   | forsterite | +5.70 | **0** | 0 |
   | brucite | **0** | -4.27 | 0 |
   | talc, hectorite | +17.09 | -8.54 | 0 |

   Mgo first is right for the most common case (Mg-substituted dioctahedral clays). It also agrees with the Op entry that already wins, which has the forsterite value.
4. **-noparam with -ff min.** Before, all angles were written with k = 0. Leaving out all parameters cannot work for MINFF, because the O-M-O and M-O-M angles have no generic angle types: their angle is taken from the structure, and the same type triplet can be 78, 96 or 168 deg in one crystal. With !6614, `-noparam` leaves out only the hydrogen angles, which the force field defines, and their reference angle then comes from the table (110 or 109.47 deg). This was checked with grompp on talc (Mg-O-H 50.208), kaolinite (Al-O-H 125.52) and a montmorillonite platelet with edge Al-OH2 groups (all three H-angle types in one topology).
5. **Why not -aH and -ktH instead.** Both apply one value to all angles involving hydrogen, so M-O-H (110 deg; 125.52 for Al/Si, 50.208 for Mg) and H-O-H (109.47 deg, 383.0) cannot differ. `-noparam` is the only mode that gives the force-field values for all of them; the help of !6614 says so.
6. **Test on a hexagonal montmorillonite platelet** (1680 atoms: 122 Al, 28 Mg, 300 Si, 960 O, 270 H, with edge Al-OH2, Al-OH and Si-OH groups), with the default table and both MRs: all 1680 atoms get the same type as a reference MINFF topology made independently (13 types, including Oalhh, Oalh, Oalsi and Osih at the edges), the total charge is -28.00 (one per Mg, neutral edges), and grompp runs without errors with and without `-noparam`. With `-noparam`, grompp takes Al-O-H 110/125.52, Mg-O-H 110/50.208 and H-Oalhh-H 109.47/383.0 from min.ff.
7. **-n2t as input file.** New file type efN2T (.n2t), added at the end of the enum so that the existing file-type numbers stay the same.
8. **Duplicate warning.** x2top had logger targets for stdout (Info) and stderr (Warning). A target also gets the more important levels, so warnings were printed twice. grompp and pdb2gmx use the same setup and may print their logger warnings twice too. That is not changed here.
9. **Test data.** The MINFF tests used a reduced copy of min.ff in the test data. They now use share/top/min.ff, so there is only one copy to keep in sync with the MINFF parameter files.
