<!--
DRAFT comment for https://gitlab.com/gromacs/gromacs/-/merge_requests/6550, not posted.
Post this before the forum post (the forum post links to the MR).
Type the @mention as plain text (no backticks) so the person is notified.
Numbers: stock v2027-beta vs v2027-beta + the three commits of this MR, kaolinite supercells, x2top -ff min -pbc,
macOS arm64, Release build.
-->

I tested `gmx x2top -ff min` in the 2027 beta (v2027-beta). The output is correct, but the beta still has the all-pairs bond search and the other two quadratic steps that this MR removes. Kaolinite supercells, `-ff min -pbc`:

| atoms | 2027-beta | beta + this MR |
|---|---|---|
| 3,264 | 42.9 s | 0.10 s |
| 11,900 | 566.6 s | 0.36 s |
| 44,064 | not run | 1.33 s |

The topologies are identical apart from the header comment, both plain and with `-smear`. The three commits apply to v2027-beta without conflicts, and `gmxpreprocess-test` passes (350 tests).

Mineral systems with tens of thousands of atoms are normal for people using the new MINFF mode, so the current run time makes it hard to use in the 2027 release. Two requests:

1. Could someone start the pipeline? It has not run, because the MR is from a fork.
2. Following up on my note in the description about `release-2027` versus `main`: @lmuellender, would you consider this for 2027.0 as a fix for the new x2top mode? If so I can retarget the MR to `release-2027`, and `main` would get it by the usual merge. If it should wait for the next release, `main` is fine. I will rebase onto whichever branch it ends up on.

This is independent of the `-ktH` default fix that I am preparing as a separate MR.
