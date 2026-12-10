# Forum post (developer forum, development/contributions category)

**Title:** Review request: x2top support for the MINFF mineral force field (MR !6364), before the Nov 9 freeze

Hi all,

I opened merge request !6364 on October 15: https://gitlab.com/gromacs/gromacs/-/merge_requests/6364

It adds an optional MINFF output mode to `gmx x2top` (`-ff min`, `-n2t`, `-smear`, `-dH/-dM/-aH`), the first unit tests for x2top (12 tests), a release note, and the `min.ff` force field directory in `share/top`. The behaviour for the existing force fields is unchanged (OPLS-AA output is byte-identical to stock 2026.4). The MINFF preprint is at https://doi.org/10.48550/arXiv.2610.18220.

I have so far had no reviewer and no CI run. Could a maintainer start the pipeline and suggest a reviewer? I know the feature freeze is on November 9, so I would also like to hear early if this is not realistic for this release. I am happy to split the series, drop the `min.ff` data commit or the optional `-smear` commit, and rebase on the current `main`.

Thanks,
Michael Holmboe

---

# Comment on the merge request (!6364)

Could a maintainer please start the CI pipeline for this merge request and assign reviewers? This is my first contribution, so the pipeline needs approval to run.

Status: all 10 commits build and pass the tests on my machine (12 new x2top tests, whole `gmxpreprocess-test` passing, clang-format and copyright checks passing). Not tested: other platforms, double precision, MPI/GPU, the docs build.

The series is split so that the optional parts can be dropped without affecting the rest: `-smear` (commit 7) and the `min.ff` data (commit 10). I will rebase on the current `main` and re-run the tests. Given the feature freeze on November 9, I would appreciate knowing whether this can make this release, or whether a smaller first merge request would be easier to review.
