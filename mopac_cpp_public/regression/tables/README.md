# Table-level input decks (Tables 2-5, Section 3.2, Section 3.3)

The 365 decks in `../inputs/` are the recorded regression corpus. The decks that
produce the manuscript's *tables* are different collections and live here, one
directory per table, each with the deck files and an `expected.csv` of the values
measured on the v1.3.3 build pair (2026-12-23).

| Directory | Decks | Feeds |
|---|---|---|
| `table2/` | 36 (`<mol>_opt.mop`, `<mol>_1scf.mop`; 18 molecules) | Table 2 (18 molecules x 2 modes x 2 codes = 72 runs) |
| `gab/` | 48 (`<mol>_base.mop`, `<mol>_gab.mop`; 24 molecules) | Table 5 (24-molecule GAB on/off validation) |
| `alkanes/` | 2 (`c12h26_alltrans.mop`, `c16h34_alltrans.mop`) | Table 4 row 1, Section 3.1 (C12H26), Section 3.2 (C16H34) |
| `ulp88/` | 89 (`base.mop`, `q00.mop` ... `q87.mop`) + `manifest.txt` | Section 3.2, Figure 2 (88 single-ULP perturbations) |
| `mozyme/` | 3 (`benzene.mop`, `c12h26.mop`, `h2o.mop`) | Section 3.1, the MOZYME "valid inputs" example |
| `multiham/` | 12 (PM7/PM6/RM1 on H2O, CH3OH, CH4, C16H34) | Section 3.1, multi-Hamiltonian equality checks |
| `ci/` | 4 (`h2o_ci2`, `h2o_ci4`, `nh3_ci4`, `c2h4_ci2`) | Section 3.1, the C.I.=2 / C.I.=4 checks |

Notes on the collections:

- `table2/*_opt.mop` is the default PM7 deck: geometry optimisation (EF) is the
  MOPAC default, so no keyword is needed. `table2/*_1scf.mop` is the *same*
  coordinates with `1SCF` added to the keyword line; its energy is the
  first-cycle single point, and it is the value Table 2 puts in the 1SCF column.
- In `gab/`, the 18 molecules that Table 2 also covers have `_base.mop`
  byte-identical to `table2/<mol>_opt.mop`; the six remaining molecules
  (C12H26, C20H42, C6H6, C2H2, C2H4, C2H6) appear only here. `_gab.mop` is the
  same deck with the `GAB` keyword, i.e. the deterministic degenerate-basis path.
- `ulp88/` is the Section 3.2 scan: for the first cycle only, one coordinate of
  one heavy atom of the C12H26 deck is stepped by one ULP (`nextafter`), once in
  each direction, at 44 positions. `manifest.txt` gives, per file,
  `job atom coord sign` (atom index, coordinate 1-3, +1/-1); the run is the full
  EF optimisation from the perturbed start.
- `mozyme/` holds the three physically valid MOZYME inputs. The deliberately
  non-physical 143-centre boundary deck of the same section is in
  `../boundary/` together with its evidence.
- `multiham/` holds the Section 3.1 multi-Hamiltonian check: the PM7 decks of
  the three small molecules with the keyword swapped for `PM6` or `RM1` (same
  coordinates as `table2/*_1scf.mop`), plus C16H34 at its optimized geometry.
  The raw all-trans C16H34 input cannot be used for this check: at that
  starting geometry both codes report `SCF DIVERGED (RUNAWAY ENERGY)` and the
  unconverged heats differ by 0.22 kcal/mol, which says nothing about the
  translation. At the optimized geometry all nine PM7/PM6/RM1 pairs agree to
  the last printed digit.
- `ci/` holds the four configuration-interaction decks behind the C.I.=2 and
  C.I.=4 statements of Section 3.1 (`h2o_ci2`, `h2o_ci4`, `nh3_ci4`,
  `c2h4_ci2`). They were rebuilt for this study; the geometries are the
  published ones, and both codes print the same FINAL HEAT on each.

## Environment (fixed, and it matters)

Every row of `expected.csv` was produced with

```
OMP_NUM_THREADS=1   MKL_NUM_THREADS=1   MKL_CBWR=COMPATIBLE
```

on the released `x64/Release/mopac.exe` (v1.3.3, 13,392,896 bytes, mtime
2026-12-23 17:32:29) and the frozen Fortran reference rebuild
(`mopac_fortran_ref/mopac_ref.exe`, Intel ifx 2025.3.0). The 1SCF rows are the
bitwise-stable part of the tables; EF endpoints and the 88-run ULP band move at
the 1e-5 level (and, for the band, much more) if the MKL threading or the CBWR
mode is changed, which is exactly what Sections 3.1 and 3.2 report.

## Re-running

```
python run_tables.py            # all groups, 388 jobs
python run_tables.py table2     # one group
```

The script runs each `expected.csv` row in its own directory with the
environment above and reports how many rows reproduce the recorded FINAL HEAT
(1e-5 kcal/mol) and EF cycle count. On the machine of record it prints
`388/388 rows reproduce expected.csv`.

`expected.csv` columns: `job`, `code` (`cpp`/`ftn`), `heat_kcal_per_mol`,
`gradient_norm` (blank for 1SCF), `ef_cycles` (0 for 1SCF), `deck`.

## Table 4 rows 2-4 (projection variants)

Rows 2-4 of Table 4 are not separate decks: they are the same C12H26 deck run
with the port's diagnostic projection gates switched on, so `run_tables.py`
does not cover them. `alkanes/expected_table4_variants.csv` records the three
runs measured on the released binary:

| Variant | Environment | Steps | FINAL HEAT | GNORM |
|---|---|---:|---:|---:|
| default (row 1) | (none) | 170 | −66.96812 | 0.98616 |
| canonicalization | `MOPAC_CANON=1` | 1129 | −66.41945 | 0.97914 |
| canonicalization + DSPG | `MOPAC_CANON=1 MOPAC_DSPG=1` | 999 | −66.53888 | 0.82073 |
| DSPG alone | `MOPAC_DSPG=1` | 171 | −66.96845 | 0.90704 |

Both gates are off in the released binary by default (`rsp.cpp`, `ef.cpp`); they
exist only to make the basis-choice experiment of Section 3.3 reproducible.

## Reference values worth knowing

| Quantity | C++ port | Fortran reference |
|---|---:|---:|
| C12H26 all-trans EF (`alkanes/`) | 170 steps, −66.96812 | 174 steps, −67.40147 (GNORM 0.95140) |
| C16H34 all-trans EF (`alkanes/`) | 146 steps, −90.92478 | 151 steps, −90.92479 |
| C12H26 ULP band (`ulp88/`, 88 runs) | −66.537 ... −67.345 (median −66.972) | −67.362 ... −67.409 (median −67.403) |
| MOZYME benzene / C12H26 / H2O (`mozyme/`) | 22.99359 / 1286.88587 / −57.78972 | identical |

## Provenance and superseded decks

The 16 `inputs/_t2_*.mop` decks are an older eight-molecule subset kept only so
that the 365-deck corpus bookkeeping stays continuous. They are **not** the
source of any Table 2 value (the old `_t2_o2_1scf` deck even carries a different
O2 geometry), and `table2/` above is authoritative. Nothing in the manuscript
cites them.

