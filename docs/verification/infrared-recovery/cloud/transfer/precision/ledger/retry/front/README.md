# IR transport near the flux peak at Run 98 step 1042

The [coupled angular trials](coupled/README.md) refine the same
quadrature inside the solver and compare the resulting surface CMB
balance with the flux in the hot interior.

**The local IR flux derivative remains unresolved.** On the same
656.378244 s interval, a single coupled step predicts that the outward
comoving flux at face 32 increases by 37,270 erg cm⁻² s⁻¹. Sixteen
steps predict a decrease of 256,556. The flux itself stays outward.
Face 33 shows the opposite trends. The temperature differences decrease
much faster than the flux differences.

![Changes in comoving IR flux at two neighboring faces](flux.svg)

## Refining the coupled timestep

[State comparisons](profiles.csv) · [Flux history](faces.csv) ·
[Solver work](work.csv) · [Radiation residuals](radiation.csv) ·
[LW exposure](exposure.csv)

All 31 accepted steps use TR-BDF2 with no rejections. The one-, two-
and four-step schedules reproduce every accepted state and both log
tables from the [earlier trials](../README.md). No experimental result
was installed in Run 98. Each row compares two schedules, using the
largest absolute temperature and H₂ fraction differences at the final
clock. Flux differences are maximum absolute differences over all
faces divided by the peak absolute comoving group 1 flux on the coarser
schedule at that time.

| Steps | ΔT (K) | Absolute ΔH₂ | Final flux gap | Largest gap at shared clocks | Face and time (s) of largest gap |
|---|---:|---:|---:|---:|---|
| 1 to 2 | 0.04535 | 2.11e−6 | 1.60e−4 | 1.60e−4 | 33 at 656.38 |
| 2 to 4 | 0.01109 | 3.43e−7 | 1.40e−4 | 2.15e−4 | 33 at 328.19 |
| 4 to 8 | 0.002736 | 1.39e−7 | 1.47e−4 | 1.63e−4 | 33 at 164.09 |
| 8 to 16 | 0.0006794 | 7.32e−9 | 8.08e−5 | 1.68e−4 | 32 at 164.09 |

At sixteen steps the timestep of 41.02 s lies between the adjacent
radial light crossing times of 36.85 and 47.71 s. The whole-step
absolute energy imbalances summed and divided by gross H₂ escape rise
from 2.23e−5 for one step to 2.78e−4 for sixteen. The fine trajectory
costs 397 GMRES iterations against 36 for the full step. Shortening
the timestep alone does not settle either the ledger or the peak flux.

## Where the flux changes

The implicit equation blends the radiation momentum residual and
a constraint matching lab-frame transport to angular flux. The
[decomposition](split.csv) at a BDF endpoint uses the identity

    comoving flux = angular flux + (transported − angular) + (comoving − transported)

At face 32 on the final clock, going from eight to sixteen steps gives
−148,458 from angular flux, +97,584 from the difference between
transported and angular flux, and −4.51 from the frame conversion,
all in erg cm⁻² s⁻¹. Together they give −50,878. Across all common
endpoints the largest change in the angular weight on faces 26–44 is
1.53e−10 or less. The largest assembled face residual on these faces
at either stage is below 3.90e−6 in the same flux units. This accounts
for the terms at accepted states. It cannot establish the cause of
the time dependence or exclude an effect of the fixed blend.

## Angular sensitivity at prescribed material conditions

[Final fluxes](angles.csv) · [Signs and numerical checks](checks.csv)

On the sixteen-step schedule at face 33, evolving the subdivided rays
from a stationary angular shape gives the following changes relative
to the original lab-frame angular flux. This is a separate measurement
from the comoving flux in the time comparison.

| Rings per annulus | 1 | 2 | 4 | 8 | 16 | 32 |
|---|---:|---:|---:|---:|---:|---:|
| Relative change | 0 | −0.8491% | −1.1251% | −1.2050% | −1.2261% | −1.2316% |

The nominal angular result is 6.29371e8 erg cm⁻² s⁻¹. At 32 rings
it becomes 6.21620e8. Replicating the old means uniformly instead
gives a final flux within 65 erg cm⁻² s⁻¹ of the shaped result on
this schedule. But uniform replication at 32 rings yields 22, 16,
10 and 5 negative endpoint samples on the one-, two-, four- and
eight-step grids respectively. The shaped initialization stays positive
on all five grids. At native resolution the direct integration matches
the solver angular flux to within 1.03e−15 of the gross intensity scale.
The maximum relative error in reconstructed shell volume is 8.89e−16.

The next test should repeat the angular refinement inside the coupled
calculation, including pressure factors, moment matching, projection
and energy exchange. Check the initial angular history using an
upstream interval. The current 1.23% response is large enough to
warrant that test, but the error in the fully coupled solution remains unknown.

## What the diagnostics measure

The [stage extraction](../../../../../../../../../test/ir_front_stages.jl)
starts each schedule from the same step 1042 state with compensated
group energies. Targets are computed independently as fractions of
the proposed interval. Each trial must land on the exact two-part
clocks and preserve the grid. An early diagnostic additionally
required every duration to equal the nominal quotient in binary64.
The fifth target on the finer grids needs a slightly different width.
The final check uses each actual duration and the exact target clock.
No time tolerance or physical field was adjusted.

The [angular experiment](../../../../../../../../../test/ir_front_angles.jl)
reconstructs both stages from the accepted histories. It verifies each
stored angular endpoint and the weighted face equation, retaining the
same material coefficients, incoming CMB, outgoing gains and fractional
projection of angular means as the coupled solver. It then subdivides
each impact annulus into 1, 2, 4, 8, 16 or 32 rings equally spaced in
the height of the tangent shell. Weights are exact projected areas.
Mean lengths follow from intersection volumes. Turning rays miss the
inner sphere of their shell. The integral of both directions over all
subannuli must recover the volume of each radial shell.

Three reconstructions distinguish different uses of the old radiation.

- `localstage` starts each quadrature point anew with the solver's old
  means replicated across its corresponding rings. It tests sensitivity
  within a stage. It has no new angular endpoints.
- `flat` starts from replicated means only at the first checkpoint,
  then carries the angular history forward through both TR-BDF2 stages.
- `shaped` also evolves the angular history. Its initialization uses a
  stationary formal solution through the initial medium, including the
  bath, without interface gains. It rescales every parent segment and
  direction separately to preserve the original volume-weighted total
  intensity. Only the distribution within an angular bin changes.
  No unique distribution can be recovered from one saved mean.

Endpoint signs are checked on total intensities after TR extrapolation
and at BDF completion. The auxiliary BDF history is allowed to be signed.
No negative history is clipped. A trial with a negative endpoint can
only diagnose a failure. The pressure factors and gas are never fed
back from the subannuli, and gains and projections are prescribed.
Thus the refined sweeps need not balance the original energy ledger.

The [sphere test](../../../../../../../../../test/test_ir_front_angles.jl)
checks every subdivision against the analytic illuminated sphere and
tests the stationary solution at three light crossing ratios. The
[144 assertions](sphere.log) cover cooling, equilibrium and heating
relative to the bath. The [table audit](../../../../../../../../../test/check_ir_front.py)
also verifies face positions, stage fluxes, ordering and reuse of the
same start. In the stage tables `j` starts at one for the origin and
`face` is the adjacent inner shell index j−1. The [face history](faces.csv)
uses one-based array indices throughout.

## Reproduction

Use the verification checkout with scripts from
`fb5951a5e8e7416943dc00278cc65094bcd89ab1`. Rebuild all tables and
the plot from the archived numerical data using Bash, Python 3.12.7,
h5dump and h5diff. The [stage archive](stages.tar.xz) contains
accepted endpoints, internal TR states and measured face data.
The TR files lack a continuation clock. Never resume them.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/retry/front
(cd "$d/.." && shasum -a 256 -c inputs.sha256)
(cd "$d" && shasum -a 256 -c inputs.sha256)
w=$(mktemp -d)
tar -xJf "$d/../checks.tar.xz" -C "$w" window
tar -xJf "$d/stages.tar.xz" -C "$w"
python3 -B test/check_ir_front.py "$w/window" "$w" "$w/check"
python3 -B test/plot_hot_faces.py "$w/check/faces.csv" >"$w/check/flux.svg"
for file in "$w/check/"*; do cmp "$file" "$d/${file##*/}"; done
```

To repeat the numerical work, use the same precompiled H checkout,
Julia 1.12.6 and verified LIT tables as the [parent experiment](../README.md#reproduction).
The numerical checks use one Julia and one BLAS thread per process.
The original runs used separate processes for eight and sixteen steps.
The commands below run them sequentially. Wall times, compilation and
allocation counters can change.

```bash
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
jl=(julia --project="$H" --startup-file=no --compiled-modules=existing -t1)
u=$(mktemp -d)
mkdir "$u/grids" "$u/angles"
"${jl[@]}" test/test_ir_front_angles.jl
for levels in "1 2 4" 8 16; do
    read -ra grid <<<"$levels"
    "${jl[@]}" test/ir_front_stages.jl "$LIT" "$w/window" "$u/grids" "${grid[@]}"
    "${jl[@]}" test/ir_front_angles.jl "$LIT" "$w/window" "$u/grids" "$u/angles" "${grid[@]}"
done
python3 -B test/check_ir_front.py "$w/window" "$u" "$u/check"
for file in "$u/check/"*; do cmp "$file" "$d/${file##*/}"; done
```
