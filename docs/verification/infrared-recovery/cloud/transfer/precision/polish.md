# Applying the correction before H₂ transfer

[Work](polish/work.csv) · [Profiles](polish/profiles.csv) ·
[Continuum](polish/radiation.csv) · [Faces](polish/faces.csv) ·
[LW rates](polish/exposure.csv) · [Numerical replay](polish.tar.xz)

## Method

The [frozen-stage tests](corrections.md) suggest trying an extra local
radiation correction even where gas balance already passes. Here
we apply one proposal after a successful gas check, **before** each
H₂ transfer refresh. Changed states feed into the next solve and
the timestep error estimate. This includes intermediate iterations.
The correction is optional. It must meet the existing Newton budget,
residual, mode, gas, radiation and convection tests. Failed proposals
leave the state untouched. The line, IR history and step acceptance
checks still run.

The pinned Julia driver installs the change in memory for this
experiment only. Each schedule starts from the same compensated
checkpoint 706 and uses the same clocks as its unmodified counterpart.
The checker verifies the transfer count including cache reuses, stage
order and durations. Secant iteration uses one initial field per stage
and one refresh for each call logged here. The checker rejects traces
with a retry because the trial lacks a log of rejected stages.

## Results

The comparison uses the [original trials](matched.md) as the baseline.
All 28 extra proposals pass. No step is rejected. The number of full
H₂ transfers remains 6, 11 and 21 respectively.

| Steps | GMRES before / after | Absolute continuum residual before / after (erg) | Absolute energy imbalance / H₂ escape before / after |
|---:|---:|---:|---:|
| 1 | 32 / 30 | 2.415e34 / 6.089e32 | 4.842e-5 / 4.842e-5 |
| 2 | 58 / 53 | 2.972e37 / 6.365e33 | 1.641e-4 / 1.642e-4 |
| 4 | 120 / 123 | 1.167e38 / 1.846e34 | 1.872e-4 / 1.945e-4 |

Across the three schedules, paired endpoint differences are below
8.74e-11 K in temperature, 6.22e-15 in absolute H₂ fraction and
1.08e-14 of peak IR flux. The maximum shell residual integral
divided by stored radiation energy now stays below 0.040, peaking
in shell 14 with group 2 contributing most on each step. This local
stiffness measure can change dramatically with almost no change to
the solution. Comparisons between different time grids still show
the [same IR discrepancy](grid.md).

In profiles.csv, equal step counts compare the baseline against the
extra correction. Unequal counts compare the corrected schedules at
each common target. The field differences use one-based shell or
face indices. The face table reports radii in cm, fluxes in
erg cm⁻² s⁻¹ and outer-adjacent shell energy densities in erg cm⁻³.

Keep this as a diagnostic. The integrated residual improves, but the
correction costs another residual evaluation and the four-step case
takes more linear iterations. The relative increase in its whole-step
imbalance is 3.9%. Before changing the production solve, isolate the
other contributions to the energy ledger and test the IR angular
transport under joint spatial and temporal refinement.

## Reproduction

Use the [matched environment](matched.md) with verification checkout
`cba486d6` and solver `1796675b`.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/transfer/precision
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/controls.tar.xz" -C "$w" cloud
tar -xJf "$p/replays.tar.xz" -C "$w" late
tar -xJf "$p/polish.tar.xz" -C "$w"
python3 -B test/check_hot_exchange_grid.py --polish "$w" "$w/report"
for name in work profiles radiation exposure faces; do
    cmp "$p/polish/$name.csv" "$w/report/$name.csv"
done
```

For a numerical rerun in a fresh directory, replace extraction of
polish.tar.xz with the following command. Keep the original one-thread
limits, precompiled H project and Run 98 LIT tables.

```bash
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 \
    test/trial_hot_polish.jl "$LIT" "$w/cloud" "$w/late" "$w/polish"
```
