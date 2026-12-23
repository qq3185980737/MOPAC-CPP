# Corpus re-run on the released build (2026-12-23)

Result of re-running the whole released set with the shipped v1.3.3 binary
(`mopac_cpp_public/x64/Release/mopac.exe`, 13,392,896 bytes,
mtime 2026-12-23 17:32:29), each deck in its own working directory, single-threaded
(`OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `MKL_CBWR=COMPATIBLE`).

| Quantity | Value |
|---|---|
| Decks under `regression/inputs/` | 365 (349 recorded corpus + 16 legacy table-2 subset) |
| Decks run in this pass | 365 |
| Decks that exited with rc = 0 | 365 |
| Paired with a Fortran `.arc` summary | 327 |
| Pairwise bit-identical FINAL HEAT | **324** |
| Differing pairs | 3 |
| Decks without a reference `.arc` (MD/DRC and the 16 Table 2 decks) | 38 |
| Table-level decks re-run separately (`regression/tables/`) | 190, all rows reproduce `expected.csv` (388 runs) |
| Wall clock for the whole pass | 173.4 s |

Machine-readable detail: `regression_349_summary_20261223.json`
(`summary` plus one record per deck: `name`, `rc`, `seconds`, `heat`, `ftn_heat`, `paired`, `match`).
The 349-deck corpus server is also refreshed: `regression/out_cpp/` now holds outputs
produced by the v1.3.3 binary (same pass: 349 decks, rc = 0 on
349, 327 paired, 324 identical),
so `regression/cmp_corpus.py` reproduces the numbers below from the deposited files alone.

## The three differing pairs

| Deck | C++ FINAL HEAT | Fortran `.arc` | Difference | Mechanism |
|---|---:|---:|---:|---|
| `_mx_opt_am1_ch4` | -8.78879 | -8.78878 | 1e-5 | EF endpoint selection on a 1-ULP-chaotic surface |
| `_mx_opt_am1_ch4_o` | -8.78879 | -8.78878 | 1e-5 | same deck, UHF/open-shell variant |
| `_val_ef` | -4.26000 | -4.25995 | 5e-5 | NH3 gradient-norm check; EF at fixed geometry |

All other 324 pairs are identical as printed, including every single-point (318 of them:
209 COSMO, 61 PM7, 17 AM1, 16 PM3, 12 MNDO, 2 charge-tagged, 2 plain) and six of the
EF tasks. Consistent with Section 3.2, EF trajectories are reproducible within a fixed
build pair but not across builds; the differences above are endpoint selection, not
translation error.

## Corpus correction made in this pass

Two reference files were stale, not the code: `_mx_pm7_ch3oh.arc` and
`_mx_pm7_ch3oh_o.arc` still carried the FINAL HEAT of the pre-2026-12-22 geometry
(204.74382 kcal/mol, an unphysical value for neutral CH3OH) because the input deck
coordinates were updated in commit `aebb63f` and the recorded `.arc` was not regenerated.
Both were regenerated with the frozen Fortran reference binary; both codes now print
-47.46208 kcal/mol for the current geometry, and both decks count as identical pairs.
