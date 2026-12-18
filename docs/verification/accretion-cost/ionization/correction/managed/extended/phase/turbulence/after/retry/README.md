# Why Run 100 took three attempts at step 1629

**All 50 inner Newton solves on the two rejected attempts converged.**
Both attempts exhausted the midpoint coupling loop while checking gas
energy with the H₂ field held fixed. The solver labels both failures
as Newton retries. The two kinds of convergence can be distinguished
only by inspecting the stage checks.

[Attempts](stages.csv) · [Corrections at the failing shell](rejected.csv.xz) ·
[Fixed-state test](response.csv) · [Integrated budgets](work.csv) ·
[Final fields](profiles.csv.xz) · [Enclosed mass changes](rates.csv.xz)

## What forced the timestep down?

| Attempt | Full step (s) | Stage | Gas solves | GMRES iterations | First corrections failing gas check |
| --- | ---: | --- | ---: | ---: | ---: |
| 1 | 13,269.68 | TR | 25 | 158 | 25 |
| 2 | 6,634.84 | TR | 25 | 155 | 25 |
| 3 | 3,317.42 | TR | 7 | 47 | 5 |
| 3 | 3,317.42 | BDF2 | 3 | 29 | 1 |

The two discarded attempts account for 313 of 389 GMRES iterations.
The largest final scaled Newton residual on those 50 solves was
1.67 × 10⁻¹³. The largest final Newton update was 3.29 × 10⁻⁸.
The reported time-error estimate of 0.00675 is for the third attempt.
It says nothing about the rejected timesteps.

In a shell with a combined temperature and radiation equation,
subtract all six continuum residuals from the temperature row to
recover the gas residual. For stage duration h and shell mass Δm,
Titan requires |Rgas| h / (10⁻⁶ Δm cₛ²) ≤ 1. The check occurs
after Newton returns and before refreshing the H₂ transfer. Each pass
also has to stay inside the remaining Newton update budget. The
[earlier retry](../../../../../../../retry/README.md) describes the same cancellation problem.

In the two rejected attempts, the first local correction included
the IR group. The remaining peak gas residual ranged from 1.10 to
3.28 times tolerance. The peak was in shell 21 on 23 calls and
shell 20 on 15. The other peaks were in shells 17, 18 and 22.
Shell 21 ends at the reported surface of 4.066 R☉. The next
shell ends at the reported accretion shock of 5.264 R☉.

At the peak shell, the signed contribution of group 2
(0.7551–11.2 eV) divided by the gas residual ranged from 0.934
to 1.080. Group 3 (Lyman–Werner) contributed at most 7.68 × 10⁻⁶
in magnitude. The temperature term and all groups other than
group 2 summed to at most 0.184 times the tolerance there.
This decomposition explains a particular residual. Dropping an
equation would also change the state and the other terms.

A fallback then left IR unchanged while correcting the other
groups. All 50 such proposals failed by factors of 56.9 to 779.5.
The peak moved to the interior where IR accounted for nearly all
the gas residual. In rejected.csv the three band fractions use
−Rgroup/Rgas and `other_than_band2` uses the signed sum of the
remaining terms divided by the tolerance at that shell.

## Which change helped?

Restart the [accelerated solver](../../../../README.md) at the same
step 1628 checkpoint, with the original timestep proposal. Its first
Newton solve gives the identical held gas check. Repeating the old
correction on the saved state reproduces the reference peak record
exactly, including all six signed terms. Its residual is **2.404**
times tolerance in shell 18. With the direct atomic line response in
the correction, the peak is **0.854** in shell 19. The original
13,269.68 s proposal passes.

For each corrected state the observer saves the inputs before the
correction. Once the replay reaches its final clock, it reconstructs
the full residual at those inputs and requires exact agreement in
every equation. It then compares two diagonal estimates of the response
to group energy. Both use V/h + θ Δm c κ. In combined rows the
second subtracts θ V ∂Λ/∂E from this coefficient, holding atomic
populations, continuum coefficients and transport fixed. The full
residual is evaluated again for each proposal. Both estimates retain
the same source terms. Neither changes the H₂ transfer or its tolerance.

On all eight recorded inputs the second estimate reproduces the actual
first correction's peak record. The gas check passes in all eight and
the solver accepts all eight without needing a second pass. Without
the atomic line derivative, five fail, including all four on the
first step. Only the first input is shared with the reference solve.
After that the test isolates sensitivity at the accelerated states.
The comparison between entire paths includes the other solver changes.

## Matched physical time

Both paths advanced 16,587.104372 s on the same fixed 101-shell mesh.
The accelerated second step was capped at the remaining 3,317.42 s to
land on both words of Run 100's step 1632 clock. Its local step numbers
are independent of the reference. All retained steps used TR-BDF2.

| Quantity | Run 100 | Accelerated replay |
| --- | ---: | ---: |
| Steps | 4 | 2 |
| GMRES iterations | 595 | 88 |
| H₂ transfers | 20 | 11 |
| Sum of absolute step energy imbalances / H₂ escape | 8.18 × 10⁻⁶ | 1.91 × 10⁻⁶ |
| Absolute held versus escaped H₂ energy gap (erg) | 6.94 × 10²⁹ | 4.63 × 10³⁰ |
| Integrated absolute continuum residual (erg) | 3.88 × 10³⁸ | 1.10 × 10³⁸ |
| Inflow at face 22 (M☉/yr) | 0.1050727 | 0.1050713 |
| Inflow at face 23 (M☉/yr) | 0.1142969 | 0.1142960 |

Both solutions gained 2.64489 × 10⁻⁷ M☉ from the imposed inflow.
The relative discrepancies at the outer face were 6.0 × 10⁻¹⁶
and −3.12 × 10⁻¹⁴. The rate at a fixed face is the change in
enclosed gas mass from the origin divided by the elapsed time.
The [gravity work audit](gravity/README.md) finds a large local
correction at face 22 in both solutions.

Maximum absolute endpoint differences were 0.01133 K in shell 13,
1.764 cm/s at face 22 and 1.952 × 10⁻⁶ in H₂ fraction in shell 23.
H₂ escape differed by 7.1 × 10⁻¹¹ in relative terms. The held versus
escaped gap grew even though the overall energy imbalance decreased.
This short test supports retaining the atomic response with the full
residual checks. It gives no long-term error bound. Compilation,
observer copies and pauses affect wall times. Run 101 also paused
during verification, so exclude steps 565–569 from timing comparisons.

## Reproduce

For the [archived states and traces](replay.tar.xz) use Python 3.12,
HDF5 command line tools and XZ from the verification checkout.

```sh
set -e
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed/extended/phase/turbulence/after/retry
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/replay.tar.xz" -C "$w"
python3 -B test/check_retry_response.py "$w" "$w/report"
for f in stages response work; do cmp "$d/$f.csv" "$w/report/$f.csv"; done
for f in rejected profiles rates; do
    xz -dc "$d/$f.csv.xz" | cmp - "$w/report/$f.csv"
done
```

For live recomputation use Julia 1.12.6 and clean solver checkouts
H at `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` and
B at `b5830409d6b7bbd651134ec692a7624db3da94f2`.
Use the saved Manifest.toml and verified v1 molecular data directory
LIT. The original baseline used the observer in `1d68d545`.
The observer checks source hashes before installing process-local
instrumentation. The reference path must reproduce the published
checkpoint. Cost columns vary when recomputing.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
mkdir "$w/new"
cp -R "$w/anchor" "$w/new/"
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 \
    test/precision_newton.jl "$LIT" "$w/new/anchor" "$w/new/baseline" 1629
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
    test/precision_newton.jl --response "$LIT" "$w/new/anchor" "$w/new/branch" 1628 1632
python3 -B test/check_retry_response.py "$w/new" "$w/new/report"
```
