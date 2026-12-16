# Weak Lyman–Werner radiation and surface precision at z = 19

The [chemical timestep follow-up](../chemistry/README.md) measures the
remaining electron bias and compares rate-based time proposals with
finer versions of the same cloud.

[Strict controls](results/controls.csv) · [Matched profiles](results/matched.csv)
· [Timesteps](results/steps.csv) · [Retries](results/retries.csv)
· [Work and conservation](results/summary.csv) · [Shell integrals](results/shells.csv)
· [Refinement differences](results/differences.csv)

Use the [guarded stopping rule](../README.md) for further moving-cloud
tests. Keep solving LW transport every step and keep the other balances
strict. The tests support an LW energy residual ceiling of 10⁻⁶ only
while the exposure, thermal and temperature checks pass. The ceiling
uses the configured H₂ coupling tolerance. There is no switch at a
chosen density, age or luminosity.

These are separate 100-shell component tests with a static halo and
a prescribed surface speed. They omit convection and turbulence, and
use stationary angular closure with time-dependent moments. They start
from the same original blue cloud and conditionally balanced molecular
ions as the [startup study](../README.md). They do not extend a production
trajectory. Neither stellar radiation nor an ionization front has been
validated here.

## What the LW rule changes

With the corrected infrared boundary, compare the first interval of
each refined experiment with a fresh strict solve from the same state.
Both use the same residuals, Jacobian, line solver and initial guess.
Work counts all Newton corrections in all H₂ line passes.

| Duration (s) | Strict work | Guarded work | Strict outcome |
| ---: | ---: | ---: | --- |
| 2.14444 × 10¹⁰ | 48 | 15 | accepted |
| 1.07222 × 10¹⁰ | 43 | 15 | stalled at LW shell 9 |
| 5.36109 × 10⁹ | 26 | 14 | stalled at LW shell 1 |

In the first pair, peak absolute differences were 2.82 × 10⁻¹⁸ in
the fraction of H nuclei in H₂, 3.10 × 10⁻⁹ K or less in temperature
and 9.00 × 10⁻⁷ of peak strict LW energy density. The two stalled
controls ended above 10⁻⁸ in LW alone and give no endpoint comparison.
Adding a uniform LW pulse with nominal unshielded exposure 0.1 over
2 × 10⁶ s restored the strict requirement. Both pulse runs took five
corrections. The verifier checks every numeric output file byte for byte,
apart from the input record containing the requested allowance.

### Elapsed time on the matched full step

After one warm-up, run the strict and guarded pair in both orders in
one Julia 1.12.6 process with one thread. Include output from the
coupled solve, exclude initialization and reading the archived files.
Require the numerical files to match each respective archived step.

| Solve | Seconds, first pair | Seconds, reverse pair | Allocated per call | Output per call |
| --- | ---: | ---: | ---: | ---: |
| Strict | 16.97 | 17.13 | 4.59 GB | 415,201 B |
| Guarded | 6.61 | 6.66 | 1.19 GB | 409,362 B |

The ratio of mean times is 2.57 on this shared machine for that one
interval. The [measurements](benchmark.txt) include cumulative allocation
traffic, which can reuse memory. Peak resident memory across the process
was 1.63 GB including compilation. Output here counts the common CSV
files only. The peak and the timing ratio need separate measurements
in other regimes.

The [separate allocation sample](allocation.tsv) recorded 23,640
allocations in the guarded solve at a sampling probability of 0.002.
The table attributes each sample to the first project frame and reports
sampled bytes, without multiplying by the inverse probability. A single
large allocation can distort byte rankings. The inner loop inserting
matrix entries accounts for 5,179 samples. The profiled run matched the
warm-up byte for byte. Its elapsed time includes profiler overhead and
is excluded from the timing comparison. Explicitly converting the two
group arrays to static vectors before forming the residual and scales
saved about 1% of guarded allocations and did not improve elapsed time.
That variant was discarded.

Solver `12000331` moves the matrix insertion loop into a function that
specializes on the block type. The [repeat benchmark](benchmark-block.txt)
reduced average allocation traffic by 6.9% in the guarded solve and
5.8% in the strict solve. Mean elapsed times of 6.68 and 16.92 s show
no clear additional speed gain. All four ir2 states and numerical tables
match the archive. The solver digest changes, so this comparison starts
from the native input under each solver's own restart contract.

## A different cause of retries

The original moving solver `e3a5612a` tracks infrared energy as a
leading value and a remainder. It used both for storage and only the
leading value for the exterior flux. The energy density is close to the
54.5 K background. At fixed angular factor b, changing the remainder
by δE changes the surface flux by c b δE. The same derivative is already
in the Jacobian. Solver `11f27233` applies this correction before
subtracting the velocity term. No threshold, new source or changed
gas tolerance is involved. The correction is confined to the finite
inventory transport script.

For example, at step 3 of ir2, one spacing of the leading value changes
the surface energy integral by 1.52 × 10⁻⁷ of the shell thermal scale
N_H k_B T_old. The retained low word contributes −1.68 × 10⁻⁸,
large enough to matter at the normal 10⁻⁸ tolerance. The timesteps table
reports these two quantities as `spacing_thermal` and `tail_thermal`.
For the original solver the latter is the omitted term. The verifier
reconstructs the outgoing flux and the velocity term independently.
A separate unit test at isotropic equilibrium checks both signs of a
perturbation smaller than half a spacing and unchanged interior fluxes.

All runs below keep guarded LW. Subdivide each of the two coarse
intervals, ending at 4.288875429798951 × 10¹⁰ and 6.862200687678322 × 10¹¹ s.
Keep the mechanical step controller and allow retries. Import the full
checkpoint at each subdivision. Numbers alone denote the old solver,
and the ir prefix marks the corrected one.

| Run | Accepted steps | Retries | Work including retries | Peak accumulated LW defect exposure |
| --- | ---: | ---: | ---: | ---: |
| 1 | 2 | 4 | 222 | 9.51 × 10⁻⁹ |
| 2 | 11 | 11 | 522 | 9.97 × 10⁻¹⁰ |
| ir2 | 4 | 0 | 62 | 2.30 × 10⁻⁹ |
| 4 | 11 | 4 | 272 | 1.36 × 10⁻⁹ |
| ir4 | 8 | 0 | 107 | 1.51 × 10⁻⁹ |
| 8 | 21 | 4 | 388 | 8.37 × 10⁻¹⁰ |
| ir8 | 17 | 0 | 185 | 9.72 × 10⁻¹⁰ |

Of 19 retries in runs 2, 4 and 8, the largest residual was outer
total energy in 12 and LW in seven. All seven also failed another
test. Further loosening LW alone could not accept any of those final
iterates. The corrected runs had no retries. Counts do not measure wall
time. Both eight-way schedules include a 7.62939453125 × 10⁻⁶ s step
to hit the first target after the split exactly on the two-word clock.
It took zero corrections.

## Accuracy and remaining limits

Through the first split the two solvers take identical durations at
each subdivision level. Peak differences are below 1.74 × 10⁻¹⁸ in H₂
fraction and 1.93 × 10⁻⁹ K in temperature. Subsequent retries change
the durations. Run 2 actually has a smaller time-weighted step
(sum of Δt² divided by elapsed time) than run 4. Compare the corrected
sequence for temporal refinement.

| Peak absolute endpoint change | ir2 to ir4 | ir4 to ir8 |
| --- | ---: | ---: |
| H₂ fraction | 6.44 × 10⁻⁷ | 3.60 × 10⁻⁷ |
| Electrons per H nucleus | 1.55 × 10⁻⁶ | 8.75 × 10⁻⁷ |
| Temperature (K) | 0.0125 | 0.00481 |
| LW energy (erg cm⁻³) | 1.03 × 10⁻²³ | 5.68 × 10⁻²⁴ |

The finest pair still differs by 0.875% of peak electron abundance
and 1.91% of peak LW energy. The mechanical controller alone cannot
establish chemical accuracy. On ir8 the maximum cumulative forward
shielded LW destruction was 9.94 × 10⁻¹³ in H₂ fraction. The gas lost
5.28921 × 10⁴⁴ erg to H₂ lines, which are handled separately from
the IR continuum. The peak absolute whole-cloud energy imbalance
normalized by the summed thermal scale was 3.13 × 10⁻¹¹ or less.

The shell table sums final passes of accepted steps once per moving
mass shell. For rows exceeding the strict tolerance, `defect` sums
Δt C |R|, with C converting energy density to unshielded rate and R
the integrated LW balance residual per volume. `thermal` sums
|R|/(n_H k_B T_old), and `estimate` sums the allowance times the
larger endpoint unshielded exposure. `signed_all` and `absolute_all`
include even strict rows. `exposure` uses the actual shielded rate.
`forward` is the corresponding forward loss in H₂ fraction, and
`variation` sums absolute changes from all processes. `group3` sums
the specific LW energy gain in erg/g. No shell exceeded 10⁻⁸ in
accumulated defect exposure. This is a measured local diagnostic.
It is neither an enforced cumulative budget nor an error bound for
propagation into other shells. A rising, transported source and longer
integrations still need testing before enabling a production default.

## Reproduction

From the verification checkout use Python 3.11 or later, h5dump and
the [parent requirements](../README.md). Use fresh output directories.

```sh
bash test/verify_ion_origin_refine.sh "$OUT"
bash test/verify_ion_origin_refine.sh "$COLD" "$IR" "$TABLES"
```

The first checks the parent archive and [refinements](refine.tar.xz),
then replays the equations and compares the tables. The second also
extracts solver `11f27233` from the given Git repository, repeats
the last ir2 step from a cold checkpoint and reruns all of ir2 with
`12000331`. Use the external Run 63 H₂
and CIA tables. For fresh runs use the one-thread settings in the script
and repeat with the respective solver and manifest. Run the controls
only on the corrected solver.

```sh
j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$COLD/solver")
args=("$COLD/base/initial" "$TABLES")
mkdir "$NEW"
for n in 2 4 8; do
    "${j[@]}" test/ion_origin_refine.jl "${args[@]}" "$NEW/ir$n" "$n" 4.288875429798951e10 6.862200687678322e11
done
"${j[@]}" test/ion_surface_lw.jl "${args[@]}" "$NEW/controls" 4.288875429798951e10
/usr/bin/time -l "${j[@]}" test/benchmark_ion_surface_lw.jl "${args[@]}" "$COLD" "$NEW/bench"
"${j[@]}" test/profile_ion_surface_lw.jl "${args[@]}" "$NEW/profile" 2.1444377148994755e10
/usr/bin/time -l julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$COLD/block" \
    test/benchmark_ion_surface_lw.jl "${args[@]}" "$COLD" "$NEW/bench-block"
```
