# Boundary decks: high-coordination MOZYME hybrid orbitals

These two decks exercise the case where a single atom has coordination number
`nbonds` such that `4 + nbonds > 10`, i.e. the local hybrid-orbital block
`k = 4 + nbonds` exceeds the size the Fortran 2016 reference implementation
allocates.

- `c143_q49.mop` — C40H103, PM7 MOZYME 1SCF, `CHARGE=+49`
- `c143_q51.mop` — C40H103, PM7 MOZYME 1SCF, `CHARGE=+51`

Both are compressed 143-centre stress geometries with a deliberately over-coordinated
centre (atom 2, `k = 14`). They are *not* physical minima; they exist to pin down the
domain of validity of the bitwise-equivalence claim, not to reproduce chemistry.

## Why they are here

In `hybrid.F90` the reference implementation stacks three fixed-size work arrays
(lines 17-20):

```fortran
integer,          dimension (16)  :: nf_loc, nl_loc
double precision, dimension (10)  :: eig
double precision, dimension (190) :: a
double precision, dimension (145) :: c
```

and then sets `k = 4 + nb` (line 66) with `nb = nbonds(ii)`, using `eig(1:k)` for the
eigenvalues and `c((i-1)*k+j)`, `i,j = 1..k`, for the eigenvectors, i.e. `k*k` doubles
reserved in `c`. The only guard is `if (nb > 15) go to 1000` (line 33), so for
`nb = 7..15` the sizes are violated: `k = 11..19` needs `k*k = 121..361` doubles of `c`
(but only 145 are allocated) and `k > 10` eigenvalues (but only `eig(10)` is allocated).
At `k = 14` (`nb = 10`, this deck) the reference writes 51 doubles past the end of `c`
and 4 past the end of `eig`.

The C++ port allocates `eig(20)` / `c(366)` (`k <= 19`, i.e. the full `nb <= 15` range the
reference guards for), so it is correct where the reference invokes undefined behaviour,
and it cannot reproduce the overwritten values.
These decks therefore differ by construction; the difference is a property of the
reference implementation, not a translation error.

The port reports the situation at run time instead of corrupting memory:

```
WARNING: 1 atom(s) with coordination >= 7 (4+nbonds > 10), first: atom 2, k=14.
         hybrid orbitals there cannot be bit-identical to the reference.
```

A compiler-generated bound check turns the same overwrite into a trap, which is the
memory-check evidence for the claim above: the reference rebuilt with
`/check:bounds /DBITS64` (same sources, same optimisation level) stops in `hybrid.F90`
line 98 with

```
forrtl: severe (408): fort: (10): Subscript #1 of the array C has value 155
        which is greater than the upper bound of 145
```

The run, the build flags and the output produced before the trap are kept in
`evidence_bounds_c143_q51/`.

## Recorded values (Release, `/arch:AVX2`, `MKL_CBWR=COMPATIBLE`, MKL/OMP 1 thread)

| deck        | FINAL HEAT OF FORMATION (C++) | note |
|-------------|-------------------------------|------|
| `c143_q49`  | 233660.08316 kcal/mol         | outside reference domain |
| `c143_q51`  | 238213.69696 kcal/mol         | outside reference domain; reference gives 238200.40 (13.30 kcal/mol apart) |

These decks are therefore excluded from the bitwise pass/fail corpus under
`regression/inputs` (349 decks) and recorded as "outside the reference
implementation's effective domain". The applicability criterion for the
bitwise claim is `4 + nbonds <= 10`, verifiable from the run-time warning above.

## Running

```
mopac.exe c143_q51.mop
```

Both decks are single-point, so they finish in a few seconds and write `p.out`.
