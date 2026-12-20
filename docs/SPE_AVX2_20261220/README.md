# SPE AVX2 branch — 2026-12-20

This branch is based on the frozen `v1.2.0` tag and adds only the SPE-relevant
`/arch:AVX2` build change plus the latest SPE verification documents and results.
It does **not** include the PM7-OH, local-spin, or MD changes from `pm7oh-main`.

## Branch identity

- Base: `v1.2.0` (8dc5149)
- Branch: `spe-v1.2.0-avx2`
- Code change: `mopac_cpp_public/MOPAC_Cpp.vcxproj` `/arch:AVX512` -> `/arch:AVX2`
- Build: MSVC 2022 Release x64, `bin/mopac.exe`
- Binary: 13,569,024 bytes

## What was added

- Latest SPE manuscript revision, response letter, and cover letter.
- The 349-input regression summary run with this AVX2 binary.
- AVX2 vs official Fortran Release timing results.
- AVX2 FBDR thread-scaling results (1/4/8/16 threads).

## Important result

The AVX2 build changes EF-optimization trajectories relative to the v1.2.0
recorded outputs. The archived comparison now gives:

- 327 Fortran-paired inputs
- 326 FINAL HEAT values matching the Fortran `.arc` files
- 1 remaining EF mismatch: `_val_ef` (`-4.26000` vs `-4.25995`)
- 22 MD/DRC inputs have no Fortran `.arc` summary
- 349/349 inputs exit normally

The 320/320 non-EF diagonalization-path claim remains separable; however the
manuscript text that says "7 EF mismatches" is a v1.2.0 statement and must be
updated if this branch becomes the paper's code baseline.

## Performance (same run, single thread)

| Workload | Official Fortran Release | AVX2 C++ | C++/Fortran |
|---|---:|---:|---:|
| C80H162 | 0.9812 s | 1.3162 s | 1.34x |
| C120H242 | 1.8531 s | 2.6503 s | 1.43x |

Five timed runs after one warm-up, medians; `OMP_NUM_THREADS=1`,
`MKL_NUM_THREADS=1`.

## Thread scaling (AVX2 FBDR)

| Workload | 1 thread | 4 threads | 8 threads | 16 threads |
|---|---:|---:|---:|---:|
| C80H162 | 1.2766 s | 1.2553 s | 1.2742 s | 1.3698 s |
| C120H242 | 2.7846 s | 2.8205 s | 2.6806 s | 2.7926 s |

`FINAL HEAT` was identical for all thread counts:
C80H162 `-388.64177`, C120H242 `-580.65781` kcal/mol.

The manuscript files in this folder are the latest SPE revision, but they still
use the v1.2.0 AVX-512 performance wording. Their performance paragraph must be
updated before they are treated as the AVX2-branch version of record.
