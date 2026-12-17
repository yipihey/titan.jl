# Restoring the angular response in the LW preconditioner

[Three ways to solve step 109](costs.csv) · [Independent moment diagnostics](moments.csv) · [Fields](fields.csv) · [Repeated trials](matched.csv) · [Original attempts](baseline.csv) · [Replays](angles.tar.xz)

These are separate fixed-duration replays of Run 88. All start from the
original HDF5 checkpoints. No alternative field enters the running cloud.
The [earlier test](../weak/README.md) relaxed one correction tolerance.
This test keeps all native tolerances, source terms, equilibrium tests,
unknowns and time integration unchanged.

## Why the ordinary solve is expensive

The local matrix used to accelerate GMRES holds the angular factors
fixed. The true Jacobian-vector product includes their response to
emission and scattering across the cloud. A fractional change in one
shell's LW energy changes flux equations elsewhere. Even very low LW
energies can matter to this linear system. The residual of the linear
direction is checked directly with the full derivative. The ratio
reported as worst divides this weighted residual by its requested
target. A miss can lead to another solve. Count all calls, including
discarded directions.

| Step 109 | GMRES | Newton | Direction checks | Misses | Worst ratio | Angular matrices |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Control | 820 | 29 | 36 | 11 | 48.45 | 0 |
| Fresh only | 164 | 12 | 16 | 1 | 2.24 | 8 |
| Reuse | 27 | 10 | 10 | 0 | 0.0624 | 4 |

Each control miss exhausted the 40-iteration linear budget. The sole
miss with fresh correction came on a reused matrix. Retaining the
correction for the life of its matrix also improved the nonlinear path.
All three accepted the same physical duration with five H₂ transfers.
The error estimator was largest in density but moved between shells.

## Method

At each fresh solve, differentiate the existing angular sweep with
respect to each group 3 energy using the
[restricted derivative](../../../forces/retry/block/README.md).
Let B be the local matrix, D the omitted angular response in LW energy
and flux rows, U injection into the residual and V selection of LW
energy unknowns. Apply the compact Woodbury inverse of B + U D V from
commit 582a92fb. The reduced factor is I + V B⁻¹ U D. Reuse it only
with the band that produced it. The cross-stage scaling of the right
hand side comes first and the existing column scaling comes last.
The normal full Jacobian always supplies the Krylov products.
The corrected solve independently tests its final direction and falls
back to the ordinary solve on failure. A carried factor must exist and
the corrected radiation rows must be unprojected in this experiment.

One 101-shell factor stores a 203 × 101 derivative and a 101 × 101
reduced matrix, about 240 KiB of Float64 entries before vectors,
indices and scratch space. Forming it requires 101 differentiated
sweeps and 101 solves with the local factors. Each corrected Krylov
vector costs another local solve. The correction can therefore cost
more on easy steps. No speed or memory claim extends to other meshes.

## Does the radiation solution improve?

After the step, take copies of the two converged stages with their held
line fields. Freeze matter and other groups. Compute the LW equation
residuals normalized by absolute row sums and one unrestricted Newton
direction for LW energy and flux, including the angular derivative.
Check the 75 fully thin interior flux constraints. The diagnostic never
applies the direction. The status "budget" indicates the correction test
did not pass with zero additional updates allowed. It is separate from
the native nonlinear acceptance criterion.

| Step 109 | Largest remaining fractional energy correction at the first stage | At the endpoint |
| --- | ---: | ---: |
| Control | 0.0373 | 0.0343 |
| Fresh only | 0.00150 | 1.60e-7 |
| Reuse | 8.12e-11 | 2.58e-11 |

At the endpoint the largest absolute LW energy difference with reuse
was 3.55% of the control peak. The independent correction supports the
new solution at its own fixed material state. It cannot certify the
physical model, time accuracy or uniqueness of the coupled solution.
The largest temperature difference was 0.002074 K or less. The maximum
absolute molecular fraction change was 6.74e-10. The gas row times
stage duration in units of shell mass times sound speed squared reached
1.68e-6 in the control and 9.63e-14 with reuse. The separately developed
[gas energy check](../checked/README.md) remains necessary.

## Repeat at the accepted durations

Controls 108 and 114 cap the first proposal at the original accepted
duration. They reproduce the saved state arrays, accepted H₂ stage
records, energy and radiation budgets. Keeping the accepted duration
excludes earlier retries and changes the next proposal. For 109 the
original proposal already had this duration. The warmup and final
replay at 109 match in the entire HDF5 state and independent traces.

| Step | GMRES control → reuse | Largest additional LW correction in control → reuse | Maximum absolute temperature change (K) |
| --- | ---: | ---: | ---: |
| 108 | 1,535 → 25 | 0.0615 → 5.54e-8 | 6.15e-11 |
| 109 | 820 → 27 | 0.0373 → 8.12e-11 | 0.00207 |
| 114 | 1,051 → 27 | 0.479 → 1.52e-10 | 0.00106 |

The [direct comparison](response.csv) uses the maximum absolute gap
divided by the peak control energy in each stage. The extra direction
at the unchanged control material state reduces the gap in all six
cases. The largest endpoint gap occurs at 114 in the central sphere.
It falls from 30.1% to 4.00% of the original peak. Different midpoint
histories and gas states are still present. A single Newton direction
is a diagnostic, not an exact solution.

The repeating run took 10.79, 10.55 and 10.64 s for 108, 114 and
109 after a first call at 109 taking 69.83 s. The original managed
109 took 39.03 s. The measured step times include direction probes
in the experiments and exclude post-step moment diagnostics. The
sample is selected and compilation, machine load and instrumentation
differ. The reduction from 3,406 to 79 linear iterations measures work
on three accepted attempts. It does not predict an overall speedup
or show that the larger rejected proposals can be accepted.

## Reproduce

Follow the [retry setup](../retry/README.md) including copying the
solver source. Use a Bash shell in this verification checkout. The
historical solver commit must be in the local Git object database.
The experiment reads and verifies the two files directly from Git.

```bash
here="$d/angles"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/angles.tar.xz" -C "$root"
q="$root/angles"
program=(python3 -B test/check_native_angles.py "$r/suite")
"${program[@]}" "$q/audit/109" |cmp - "$here/costs.csv"
for mode in fields moments;do
    "${program[@]}" "$q/audit/109" "--$mode" |cmp - "$here/$mode.csv"
done
for mode in matched baseline;do
    "${program[@]}" "$q/$mode" "--$mode" |cmp - "$here/$mode.csv"
done
"${program[@]}" "$q" --response |cmp - "$here/response.csv"
```

For new measurements, use a new directory and one Julia thread with
single-threaded BLAS. The test installs its instrumentation only in
the replay process. Expect different wall times in regenerated tables.

```bash
q=$(mktemp -d)
p=test/native_angle_update.jl
"${j[@]}" "$p" --audit "$r/suite" "$LIT" "$q/audit" 109
"${j[@]}" "$p" --matched "$r/suite" "$LIT" "$q/matched" 109 108 114 109
"${j[@]}" "$p" --baseline "$r/suite" "$LIT" "$q/baseline" 114 108
"${program[@]}" "$q/audit/109" --moments
"${program[@]}" "$q/matched" --matched
"${program[@]}" "$q/baseline" --baseline
"${program[@]}" "$q" --response
```
