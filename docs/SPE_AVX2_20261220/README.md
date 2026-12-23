# Reproducibility package for the SPE submission

Current-build artefacts for the manuscript *Bitwise-verified migration of a 120,000-line
legacy quantum-chemistry code to C++17* (SPE-26-02639). Every value in
`SPE_manuscript_revised_currentvalues_20261223.docx` traces to a file in this repository;
this directory holds the summaries, the corpus and the benchmark logs that the manuscript
cites.

## What is here

| File | Content |
|---|---|
| `SPE_manuscript_revised_currentvalues_20261223.docx` / `.pdf` | Current manuscript (33 pages) |
| `SPE_manuscript_revision_trace_20261223.docx` | Redline against the previous submitted version |
| `SPE_cover_letter.docx` / `.pdf` | Cover letter |
| `response_to_reviewers_round2.docx` / `.pdf` | Point-by-point reply to the reviewers |
| `validation_current_build_20261223.md` | Corpus re-run on the released build: 365 decks, 327 pairs, 324 identical, the three exceptions named |
| `regression_349_summary_20261223.json` | Machine-readable form of the same pass, one record per deck |
| `performance_current_build_20261223.md` | Timings on the released binary, with the raw-log pointers |
| `figures/` | Figures 1-3 as 600 dpi TIFF |

Inputs, recorded outputs and the comparison script live with the code, not here:
`mopac_cpp_public/regression/` (365 decks: 349 corpus + 16 legacy table-2 subset,
`out_cpp/` from the v1.3.3
binary, `out_ftn/` from the frozen Fortran reference, `cmp_corpus.py`),
`mopac_cpp_public/regression/tables/` (the 190 table-level decks behind
Tables 2-5, Section 3.2 and the MOZYME example, with `expected.csv` per
directory and `run_tables.py`),
`mopac_cpp_public/bench/` (timing logs, `machine.md`, `results_20261223.md`),
`mopac_cpp_public/docs/data/ulp_rebuilt/` (the 88-point ULP scan).

## Build everything here was measured on

| Side | Toolchain | Flags |
|---|---|---|
| C++ port | MSVC 2022 17.14, x64 Release | `/O2 /utf-8 /arch:AVX2 /openmp /fp:contract-`, LTCG off, Intel MKL 2025.3 |
| Fortran reference | Intel `ifx` 2025.3.0, MOPAC2016 rebuild | `/O3 /fp:precise /arch:AVX2 /Qmkl:parallel /heap-arrays:10` |

Binary: `mopac_cpp_public/x64/Release/mopac.exe`, 13,392,896 bytes,
built 2026-12-23 17:32:29 from tag v1.3.3. Runtime environment frozen:
`MKL_CBWR=COMPATIBLE`, `MKL_NUM_THREADS=1`, `OMP_NUM_THREADS=1`.
Platform: `mopac_cpp_public/bench/machine.md`.

## How to check a claim

1. Single-point energies: `python mopac_cpp_public/regression/cmp_corpus.py` compares the
   deposited `out_cpp/` against `out_ftn/` and prints the pair counts.
2. The re-run behind `validation_current_build_20261223.md`: run every deck in
   `regression/inputs/` through `mopac.exe` in an isolated directory and compare the last
   `FINAL HEAT OF FORMATION` line with the `.arc` value; the JSON next to this file is the
   record of that pass.
3. Timings: `mopac_cpp_public/bench/run_timing.ps1` on `bench/machine.md` hardware.
4. ULP scan of Section 3.2: `mopac_cpp_public/regression/tables/ulp88/`
   (decks + `manifest.txt` + `expected.csv`), generated from
   `mopac_cpp_public/docs/data/ulp_rebuilt/summary_both.csv`.
5. Table 2-5 values: `python mopac_cpp_public/regression/tables/run_tables.py`
   (388 jobs; on the build pair it prints `388/388 rows reproduce expected.csv`).

## History note

An earlier snapshot (`docs/SPE_AVX2_20261220/`, 2026-12-20) carried performance and
validation numbers from the v1.2.0 + AVX2 branch (1.34x, 1.43x, 320/7, an EF mismatch of
-4.26000 vs -4.25995). Those files were superseded by the current-build measurements and
have been removed from this snapshot rather than left beside the current values, so that
the package has one number per claim. Git history keeps them.

