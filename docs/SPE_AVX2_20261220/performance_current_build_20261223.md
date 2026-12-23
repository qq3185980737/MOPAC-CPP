# Performance on the released build (2026-12-23)

All numbers were measured on the v1.3.3 release binary (`mopac_cpp_public/x64/Release/mopac.exe`,
13,392,896 bytes) with the frozen runtime environment (`MKL_CBWR=COMPATIBLE`,
`MKL_NUM_THREADS=1`, `OMP_NUM_THREADS=1`). Platform and toolchains: `mopac_cpp_public/bench/machine.md`.
Raw logs for every run: `mopac_cpp_public/bench/raw/<tag>/`; the authoritative table is
`mopac_cpp_public/bench/results_20261223.md`. Values below are the median of the
`COMPUTATION TIME` that each code prints itself (one warm-up, five timed runs).

## Like-for-like (both codes inside the reference's domain, `4 + nbonds <= 10`)

| Workload | Atoms | Deck | C++ [s] | Fortran 2016 [s] | C++/FTN |
|---|---:|---|---:|---:|---:|
| C80H162 PM7 1SCF | 242 | `benchmarks/c80h162_pm7_1scf.mop` | 0.714 | 0.688 | **1.04x** |
| C120H242 PM7 1SCF | 362 | `benchmarks/c120h242_pm7_1scf.mop` | 2.614 | 2.141 | **1.22x** |
| 150 waters PM7 MOZYME 1SCF | 452 | `bench/decks/box150_mozyme_pm7_1scf.mop` | 1.243 | 1.047 | **1.19x** |
| 300 waters PM7 MOZYME 1SCF | 902 | `bench/decks/box900_mozyme_pm7_1scf.mop` | 3.677 | 3.094 | **1.19x** |

FINAL HEAT of formation is identical to the last printed digit for the first three
workloads; the 900-water box agrees to five decimals in kcal/mol and differs in the
last printed kJ digit (about 1e-6 kcal/mol).

## FBDR (deterministic reduction) thread rows, port only

`MOPAC_DSPAR=1 MOPAC_DSPAR_NB=8`, MKL pinned to one thread; median of five runs, seconds.

| Workload | 1 thread | 4 threads | 8 threads | 16 threads |
|---|---:|---:|---:|---:|
| C80H162 | 0.707 | 0.703 | 0.704 | 0.702 |
| C120H242 | 2.681 | 2.629 | 2.616 | 2.623 |

FINAL HEAT is bit-identical across all eight configurations. Thread scaling is neutral,
which is the designed behaviour of the deterministic-reduction path: parallel summation
does not change the arithmetic order that the serial code uses.

## Not in this table

The withdrawn 143-centre MOZYME deck (C40H103, CHARGE=+51) is not a performance datum
here: the reference build overruns `eig(10)`/`c(145)` for the atom with ten neighbours,
so its wall time is not a like-for-like comparison. It is reported as an out-of-domain
case in the manuscript (Section 3.1) and in `legacy_corpus/`.
