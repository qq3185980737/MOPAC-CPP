# AVX2 branch validation — 2026-12-20

Repository: `D:\mozwork\spe-v1.2.0-avx2`
Base tag: `v1.2.0` (8dc5149)
Build: MSVC 2022 Release x64, `/arch:AVX2`, MKL 2025.3

## 349-input regression

Command: run with the branch binary on `regression/inputs/*.mop`
with `OMP_NUM_THREADS=1` and `MKL_NUM_THREADS=1`.

| Metric | Result |
|---|---:|
| Inputs | 349 |
| Exit code 0 | 349 |
| Paired with Fortran `.arc` | 327 |
| FINAL HEAT matching Fortran | 326 |
| Remaining mismatch | 1 (`_val_ef`) |
| MD/DRC without Fortran `.arc` | 22 |
| Matched recorded v1.2.0 C++ outputs | 320 |

Remaining mismatch:

```text
_val_ef    AVX2: -4.26000    Fortran: -4.25995    v1.2.0 C++: -4.25998
```

Six EF cases that differed from the Fortran `.arc` under the v1.2.0 recorded
outputs now match the Fortran values under this AVX2 build. The one remaining
case differs by 0.00005 kcal/mol.

These results mean the AVX2 branch is not simply a performance-only rebuild:
EF-optimization trajectories changed at the last printed digit for six cases.
The SPE text's "7 EF mismatches" statement refers to the v1.2.0 build pair and
must not be carried over unchanged.

## Benchmark FINAL HEAT

```text
C80H162:  -388.64177 kcal/mol
C120H242: -580.65781 kcal/mol
```

The official Fortran Release output at C120H242 was `-580.65782 kcal/mol`
(last printed digit difference, 1e-5 kcal/mol).
