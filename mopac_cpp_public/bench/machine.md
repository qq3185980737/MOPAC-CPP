# Test platform and build pair

Everything in `bench/results_20261223.md` was measured on this machine, with the
two executables described below, in one session on 2026-12-23.

## Hardware / OS

| Item | Value |
|---|---|
| CPU | AMD Ryzen 7 7840HS (Zen 4), 8 cores / 16 logical processors, 3.8 GHz nominal |
| RAM | 27.8 GB |
| OS | Windows 11 Home (Chinese), build 26300 |
| Filesystem | local NVMe |

## Build pair

| Side | Toolchain | Flags |
|---|---|---|
| C++ port | MSVC 2022 17.14, toolset 14.44.35207, x64 Release | `/O2 /utf-8 /arch:AVX2 /openmp /fp:contract-`, LTCG off, Intel MKL 2025.3 |
| Fortran reference | Intel `ifx` 2025.3.0 (build 20251023), MOPAC2016 source rebuild | `/O3 /fp:precise /arch:AVX2 /Qmkl:parallel /heap-arrays:10`, release, not a debug build |

The C++ executable used for the timings is the artifact built from the released
tag v1.3.3 (`MSBuild /t:Rebuild`, 35 s, `mopac.exe` = 13,392,896 bytes), not a
working-tree build; the timings of Section 3.6 were re-measured on that binary.

## Runtime environment (fixed on both sides)

```
MKL_CBWR=COMPATIBLE
MKL_NUM_THREADS=1
OMP_NUM_THREADS=1
```

and all determinism gates unset (`MOPAC_DSPAR`, `MOPAC_DSPAR_SCF`, `MOPAC_DSPAR_NB`,
`MOPAC_GAB`, `MOPAC_FULL_DIAG`, `MOPAC_USE_JACOBI`, `MOPAC_FAST`).

Together with `/fp:contract-` on the C++ side this pins the floating-point
environment so that both codes accumulate in the same order and round the same way;
it is the environment in which every bitwise statement of the paper holds.
Raising the thread counts leaves the numbers unchanged (see the FBDR rows of
`results_20261223.md`) but changes the timings.

## Timing protocol

One warm-up run, then five timed runs; the reported value is the median of the
`COMPUTATION TIME` that each code prints itself (process start-up excluded on
both sides). The harness is `run_timing.ps1`; every run's `p.out` is kept under
`raw/<workload>/<side>/p_run<N>.out` together with `timing.csv`.
