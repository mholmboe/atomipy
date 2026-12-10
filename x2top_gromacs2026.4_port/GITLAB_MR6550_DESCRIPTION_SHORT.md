<!--
SHORT description for !6550 (Mark Abraham asked for about a paragraph).
Paste only the text below the line. Target is now release-2027.
Longer context (timing table) is already in the MR comments; if you want it on a work item, there is no work item for !6550 yet.
-->

---

`gmx x2top` was slow for large systems because it did three quadratic steps. The bond search compared every pair of atoms, `rm2par` removed duplicate angle and dihedral parameters with a quadratic scan, and `nm2type` gathered the neighbors of each atom in several passes. This MR replaces the pair loop with a neighbor search (respecting periodic boundaries), uses `std::unique` for the duplicate removal, and gathers neighbors in a single pass. The topologies are identical to before apart from the header comment, with and without `-smear`. On kaolinite supercells with `-ff min -pbc`, 3,264 atoms took 42.9 s before and 0.10 s now, and 11,900 atoms took 566.6 s before and 0.36 s now. `gmxpreprocess-test` passes.
