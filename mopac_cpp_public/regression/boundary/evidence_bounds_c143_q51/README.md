# Array-bound evidence for the c143_q51 deck (reference implementation)

This directory holds the run that shows, with a compiler-generated bound check, where the
official MOPAC2016 source leaves the arrays it declared in `hybrid.F90`.

## Build

Same sources as the bitwise reference (`MOPAC_source_code/`), only these flags differ:

    ifx /c /O3 /check:bounds /traceback /DBITS64 /fpp /Qmkl:parallel /heap-arrays:10 /module:.

`/DBITS64` is the pre-processor switch that `readmo.F90` requires (without it, that file stops
with the deliberate `Set pre-processor directive BITS32 or BITS64` error).

The link step drops three objects that exist only for the Windows GUI and the CUDA path and that
are not part of the CPU build used for any number in the paper: `MOPAC for Windows.obj`,
`QuickWin_bits.obj`, `mult_symm_AB.obj`, `pulay_for_gpu.obj` (the last two reference the
`mamult_driver` / `call_gemm_cublas` entry points that live in the CUDA library).

## Run

    MOPAC2016_bounds.exe p.mop        (MKL_CBWR=COMPATIBLE, MKL_NUM_THREADS=1, OMP_NUM_THREADS=1)

## Result

`stderr.txt`:

    forrtl: severe (408): fort: (10): Subscript #1 of the array C has value 155 which is
    greater than the upper bound of 145
    Image              PC                Routine            Line        Source
    MOPAC2016_bounds.  ...               HYBRID                     98  hybrid.F90
    MOPAC2016_bounds.  ...               MAKVEC                     57  makvec.F90
    MOPAC2016_bounds.  ...               ITER_FOR_MOZYME           126  iter_for_MOZYME.F90
    MOPAC2016_bounds.  ...               COMPFG                    272  compfg.F90
    MOPAC2016_bounds.  ...               RUN_MOPAC                 704  run_mopac.F90

So the reference writes `c(155)` into a `dimension(145)` array, on the line that assembles the
eigenvectors (`c((i-1)*k+j)` with `k = 4 + nb = 14`, i.e. `k*k = 196` elements needed). `eig(10)`
is exceeded in the same call (the eigensolver at line 93 writes `k = 14` eigenvalues). The port
sizes the same two arrays as 20 and 366 and prints a run-time warning instead.

The deck (`p.mop`, identical to `../c143_q51.mop`), the tail of the output the reference produced
before the trap (`p.out_tail.txt`: charge +51 inferred, 52 atoms listed) and the empty `stdout.txt`
are kept here so that the whole evidence chain is inside the archive.
