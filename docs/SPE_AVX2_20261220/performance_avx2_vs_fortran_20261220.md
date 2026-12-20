# Fortran vs C++ AVX2 timing — 2026-12-20

Same machine; single thread; `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`;
one warm-up plus five timed runs; median reported.

Fortran: `D:\mopac\mopac-archive\2016_MOPAC2016\x64\Release\MOPAC2016.exe`
C++: `D:\mozwork\spe-v1.2.0-avx2\bin\mopac.exe` (v1.2.0 + AVX2)

| Workload | Fortran Release | C++ AVX2 | C++/Fortran |
|---|---:|---:|---:|
| C80H162 | 0.9812 s | 1.3162 s | 1.34x |
| C120H242 | 1.8531 s | 2.6503 s | 1.43x |

The official Fortran Release is faster on these workloads. This is the fair
Release-to-Release comparison for the AVX2 branch. Do not use the older
4.30 s vs 2.05 s Debug-reference numbers as a Release-to-Release speed claim.

## C++ FBDR thread scaling

`MOPAC_DSPAR=1`, `MOPAC_DSPAR_SCF=1`, `MOPAC_DSPAR_NB=8`, MKL single-threaded.

| Workload | 1 thread | 4 threads | 8 threads | 16 threads |
|---|---:|---:|---:|---:|
| C80H162 | 1.2766 s | 1.2553 s | 1.2742 s | 1.3698 s |
| C120H242 | 2.7846 s | 2.8205 s | 2.6806 s | 2.7926 s |

FINAL HEAT was bitwise identical across thread counts:
C80H162 `-388.64177`, C120H242 `-580.65781` kcal/mol.
