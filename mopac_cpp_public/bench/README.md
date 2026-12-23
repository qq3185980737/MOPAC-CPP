# bench/ — timing harness and raw logs for Section 3.6

This directory answers the obvious reviewer question about any timing table: *where
are the logs, the inputs and the script?*

| Path | What it is |
|---|---|
| `run_timing.ps1` | the harness: one warm-up, five timed runs, median of the `COMPUTATION TIME` each code prints |
| `machine.md` | CPU, RAM, OS, both toolchains with exact versions and flags, the frozen runtime environment |
| `results_20261223.md` | the numbers quoted in Section 3.6, with the deck paths and the raw-log locations |
| `decks/` | the two MOZYME timing decks (the C80H162 / C120H242 decks live in `../benchmarks/`) |
| `raw/<workload>/<side>/` | per-side runs: `p.mop`, `p_run1.out`, `p_run5.out`, `timing.csv`, stderr |
| `raw/intermediate_runs.zip` | the remaining repeats (runs 2–4) and their stderr, for completeness |

`<side>` is `cpp` (this port) or `ftn` (the MOPAC2016 reference, rebuilt from the
official source; see `machine.md`).

## Reproducing a row

```powershell
# from the repository root, with the Release build in mopac_cpp_public\x64\Release
$env:MOPAC_FTN_EXE = 'D:\path\to\MOPAC2016_precise_avx2.exe'
.\mopac_cpp_public\bench\run_timing.ps1 `
    -DeckPath .\mopac_cpp_public\benchmarks\c80h162_pm7_1scf.mop `
    -Tag c80h162 -Runs 5
```

The harness sets, on its own, the environment that every number in the paper
assumes: `MKL_CBWR=COMPATIBLE`, `MKL_NUM_THREADS=1`, `OMP_NUM_THREADS=1` (or the
`-Omp` value), all determinism gates unset. The optional `-Dspar <NB>` reproduces
the FBDR rows.

## What the rows show

On all four like-for-like workloads — two diagonalization-path molecules and two
MOZYME water boxes inside the reference's domain of validity — the port is 1.07×
to 1.28× **slower** than the optimised reference. The contribution of the port is
bitwise fidelity and auditability, not speed; the one previously reported
"speed-up" came from a deck on which the reference overruns its own arrays and has
been withdrawn (see `results_20261223.md`).
