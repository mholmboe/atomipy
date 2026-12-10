**Update 2026-11-23:** re-exported from the final reviewed branch of MR !6364 (`9b68117c8d`, base `eb655a2b29`), which has been merged (`b6a04790c8`).
Series: `0001`-`0010`, `0012`, `0013` here and `main-only/0011` (release note); apply in numeric order with `git am`.
Result tree equals the branch tree. See `../README.md`. The notes below are historical.

# x2top series rebased onto GROMACS main

**Updated 2026-11-02:** regenerated from branch `x2top-minff` (merge request !6364), rebased on `main` tip `8fa4544b3a`, with the updated min.ff (GitHub 2bed23e, 2026-11-02)
(the folder name `dd255a67` is historical). It is the 10-commit series: patches 1-8, `0010-...` (min.ff in `share/top`) and
`main-only/0009-...` (release note). Applying them in that order to `d2f39ef7cf` gives exactly the branch's tree. Tested on
that base: builds with no x2top/nm2type warnings, 12 x2top tests pass, whole `gmxpreprocess-test` 330 passed, 0 failed,
clang-format/copyright checks pass. The text below describes the first rebase (2026-10-09/10).

Same 8 patches as `../patches/`, rebased onto the tip of GROMACS `main` as of 2026-10-09 (`dd255a67`), where the
x2top code was moved into `namespace gmx` (the `gmx::` prefixes were dropped and the parameter lists re-aligned).
Five hunks in patches 4-7 conflicted for that reason only; they were resolved by taking the series' code with the
`gmx::` prefixes removed, and clang-formatted with `main`'s `.clang-format`.

Checked: applies with `git am` to pristine `main` files; every patch is clang-format 18.1.8 clean; the rebased
`x2top.cpp` differs from the tested 2026.4 file only by `main`'s own changes.
Verified on a real checkout of `main` (2026-10-10): builds clean, 12 x2top tests and the whole gmxpreprocess-test pass,
GROMACS' clang-format.sh and copyright.sh checks pass. See ../README.md. Test PDBs use the standard CRYST1 form (see the finding there).
`main-only/0009-...` (release note) applies to `docs/release-notes/2027/major/tools.rst` on `main`.

## Update 2026-11-03 (CI fixes)
MR !6364's pipeline failed on two jobs, fixed in the series (now 11 commits on `73d6be5d77`; `patches-on-main-dd255a67/` re-exported, the
release note is `main-only/0011-...`, and a `BondedTypes::Count` sizing patch is now 0008):
- Sanitizer job: the new in-process x2top tests exposed that `gmx_x2top()` never freed its allocations (`top`, `x`, `nbonds`,
  `excls`, `cgnr`, the n2t table, `oenv`, a `strdup`'d name) and `nm2type()` leaked its `match` arrays. Added `free_nm2type()`
  and frees at the end of `gmx_x2top()` (folded into patch 9, the tests). 0 leaks under `leaks --atExit`.
- `X2topTest.MinffSmearedChargesFromTableThatIsRight` failed on CI: `-smear` charges differed in the last float bit
  (`-0.9419999` vs `-0.942`). Smeared charges and the balancing shift are now rounded to 1e-6 (folded into patch 7); refdata updated.
Pipeline passed after these. The same two fixes were ported to `patches/` (2026.4, 9 patches, folded in the same places) and to the
single-file port (`x2top.cpp`, `nm2type.cpp`, `nm2type.h` and their `*.vs-upstream-2026.4.diff`). Verified on pristine 2026.4 + `patches/`
(Release, `GMX_USE_LMFIT=NONE`): builds with no x2top/nm2type warnings, the 12 x2top tests pass, the whole `gmxpreprocess-test` passes
(255 tests), 0 leaks with `leaks --atExit`. The single-file port builds, runs `-ff min -smear -ot itp` on kaolinite with 0 leaks and
prints the oxygen charges as `-0.942`; its fork-style output was not run against the gtest reference data.
