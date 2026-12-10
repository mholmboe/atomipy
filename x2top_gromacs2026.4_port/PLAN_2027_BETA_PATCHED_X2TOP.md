# Plan: GROMACS 2027 beta and the patched (fast) x2top

Written 2026-12-01. Feasibility only. Nothing was pushed, deployed or edited in
atomipy or the web module.

## 1. Short answer

- The speedups are three commits (the content of GROMACS MR !6550). They apply to
  `v2027-beta` (7fd5363022) with no conflicts. Nothing needs rebasing or reworking.
- The MINFF feature is already in the beta (`b6a04790c8`). So the old patch sets
  (`patches/`, `patches-on-main-dd255a67/`) and the copies of `x2top.cpp` /
  `nm2type.*` in this folder are NOT needed for the beta.
- The three commits, rebased onto the beta, are in `patches-on-2027-beta/`.
- **atomipy and the web module never call `gmx x2top`.** A grep of `atomipy/`,
  `atomipy-web-module/backend` and the vendored atomipy finds only a docstring.
  atomipy writes MINFF topologies itself. The patched x2top only helps people who
  run `gmx x2top` by hand. Moving the hosted engine (grompp, mdrun, trjconv, energy)
  to the beta is a separate decision from shipping the x2top patch.

## 2. What was verified

Patched beta = `v2027-beta` + the three patches, built in a scratch directory
(Release, fftpack, no GPU/MPI/OpenMP, `GMX_USE_LMFIT=NONE`).

| Check | Result |
|---|---|
| `git apply --check` of each patch on the clean tag | all three apply |
| `gmxpreprocess-test` | 350 passed |
| `x2top -ff min -pbc` output vs the !6550 reference build (ignoring the header comment lines) | identical on 34, 3,264, 11,900 and 44,064 atoms; `-smear` identical on 3,264 atoms |

Timings, same kaolinite supercells:

| atoms | stock 2027-beta | patched beta |
|---|---|---|
| 3,264 | 42.9 s | 0.10 s |
| 11,900 | 566.6 s | 0.36 s |
| 44,064 | not run | 1.33 s |

Not verified: mdrun behaviour of the beta, a build with SIMD kernels and FFTW,
and the build on a Cloud Build runner.

## 3. Whether to move the hosted engine to the beta

Recommendation: **not yet.** The announcement says the beta is not for published
science. The hosted image runs conda-forge 2026.4 and `.tpr` files are not
backward compatible, so a `.tpr` or checkpoint made on a beta server cannot be read
by users who run GROMACS 2026.x locally.

Suggested path:
1. Keep conda 2026.4 as the hosted engine now.
2. Re-check `v2027.0` when it is released (target mid-January 2027).
3. Whether the patch is still needed depends on !6550:
   - merged into `release-2027` before 2027.0: nothing to ship, drop the patches;
   - merged to `main` only: 2027.0 will lack it, keep the patch series and
     re-verify it against the 2027.0 tag (the three files are small, so this should
     stay easy);
   - not merged: keep the patch series.
4. Run atomipy's GROMACS tests against the new engine before switching.

If Michael still wants the beta now (for testing only), use a separate image or a
local install, not the production hosted service.

## 4. How to ship the patched binary

x2top is not a separate program. It is a subcommand of `gmx`, which is a thin
launcher over `libgromacs` (17 MB here). "Build only x2top" in practice means
building the `gmx` target and installing `bin/gmx`, `lib/libgromacs*` and
`share/gromacs/top` (8.8 MB). Option A is the recommended one.

### Option A: from-source multi-stage build, patches applied in the Dockerfile (recommended)

Add a build stage before the final stage of `atomipy-web-module/Dockerfile`:

```dockerfile
FROM mambaorg/micromamba:1.5 AS gmx-build        # same base as the final image: same glibc/libstdc++
USER root
RUN apt-get update && apt-get install -y --no-install-recommends \
      build-essential cmake git ca-certificates && rm -rf /var/lib/apt/lists/*
ARG GMX_TAG=v2027-beta                           # later: v2027.0
RUN git clone --depth 1 --branch ${GMX_TAG} https://gitlab.com/gromacs/gromacs.git /src
COPY docker/gromacs-patches/ /patches/           # the three .patch files
RUN cd /src && git apply /patches/*.patch        # build fails if a patch no longer applies
RUN cmake -S /src -B /build \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/gromacs-patched \
      -DGMX_GPU=OFF -DGMX_MPI=OFF -DGMX_HWLOC=OFF -DGMX_USE_LMFIT=NONE \
      -DGMX_SIMD=AVX2_256 -DGMX_BUILD_OWN_FFTW=ON -DBUILD_TESTING=OFF \
 && cmake --build /build -j"$(nproc)" --target install
```

In the final stage:

```dockerfile
COPY --from=gmx-build /opt/gromacs-patched /opt/gromacs-patched
ENV ATOMIPY_GMX_PATH=/opt/gromacs-patched/bin/gmx
```

Notes:
- Clone by tag, not a floating branch. For a stronger pin, use the release
  tarball and check its sha256 (the forum post gave no URL or checksum, so I could
  not record one).
- `git apply` fails the build if a patch stops applying, which is what we want.
- `GMX_SIMD=AVX2_256` is a guess that suits normal x86 Cloud Run hosts; confirm the
  CPU. Use plain `SSE4.1` if portability matters more than mdrun speed. For x2top
  alone SIMD does not matter (the tests above used the default on arm64 without
  issue) and `-DGMX_FFT_LIBRARY=fftpack` is enough.
- Do not source `GMXRC`: the existing Dockerfile comment explains that GMXRC aborts
  container startup. Setting `ATOMIPY_GMX_PATH` avoids it entirely.

### Option B: keep conda gmx, drop in only the patched binary

Not workable. The patched `gmx` must be linked against the matching `libgromacs`,
so you cannot swap one file into the conda install. It would need its own prefix
anyway, which is Option A.

### Option C: patched build next to conda gmx, used only for x2top

Possible, but atomipy has no setting for it. `ATOMIPY_GMX_PATH` switches every gmx
call. A separate x2top path would need a new atomipy setting (something like
`ATOMIPY_X2TOP_GMX`). Only worth it if the hosted engine stays on 2026.4 and a
feature that uses x2top is added.

## 5. How atomipy finds the binary

`atomipy/gromacs/runner.py` (`_default_gmx`, `_resolve_gmx`) looks in this order:

1. `$ATOMIPY_GMX_PATH` (or `$ATOMIPY_GMX`) if that path exists. It may be the `gmx`
   binary, a `GMXRC`, or an install or `bin` directory. The install's `lib` and `lib64`
   directories are added to the loader path automatically.
2. `GMXRC` under `/usr/local/gromacs*/bin/` or `/opt/gromacs*/bin/`.
3. `gmx` on `PATH` (this is how the hosted image works today, via
   `ENV PATH=$PATH:/opt/conda/envs/gmx/bin`).

So `ENV ATOMIPY_GMX_PATH=/opt/gromacs-patched/bin/gmx` is enough. No atomipy code
change is needed for Option A. Callers that pass an explicit `gmx=` argument bypass
all of this.

## 6. Cost estimates (not measured on a Cloud Build runner)

- **Build time:** on this 12-core Mac the patched beta (`gmx` and the preprocess
  tests) finished about 2 minutes after configure, but the clock jumped hours during
  the session, so I don't trust that number. For a cold Cloud Build runner with
  4 to 8 vCPUs I would plan on roughly 15 to 30 minutes. The source-deploy trigger
  would pay that on every deploy unless the gmx stage is cached, so push it as its
  own prebuilt base image tagged by GROMACS version, and have the Dockerfile pull
  it. The rebuild is only needed when the tag or the patches change.
- **Image size:** the installed prefix should be about 30 to 60 MB after stripping
  (libgromacs 17 MB, data 8.8 MB, plus the binary), against a conda gromacs env that
  pulls in its own dependencies. If the new build replaces the conda `gmx` env, the
  image probably gets smaller. I did not measure the conda env, so confirm with
  `micromamba list -n gmx` or `du`.

## 7. Related beta issues

- PDB reader zero-box regression (`GITLAB_ISSUE_CRYST1_ZERO_BOX.md`): PDBs with a
  non-`P 1` space group get an all-zero box in the beta. atomipy's own PDB writer
  uses `P 1`, so it is unaffected, but user-uploaded PDBs may hit it.
- The release note says `min.ff` is not distributed. It is (see the forum draft).
