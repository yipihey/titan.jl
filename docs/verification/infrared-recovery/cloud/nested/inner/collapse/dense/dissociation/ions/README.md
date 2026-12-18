# Can the two HD exchange routes balance together?

No. Across 1,656 shell states at 2,093–4,996 K, neutral exchange
requires **2.08–3.07 times** the HD/H₂ ratio implied by the ion
path at the same H and D densities. That conflict is independent of
the molecular partition functions. Imposing Titan's association
balance on just the neutral route reverses the current between the
routes. It leaves a large imbalance.

[Same density](matched_cycle_ions.csv) · [Same age](cycle_ions.csv) ·
[Shell extrema and sign counts](pools_ions.csv) · [Original ion records](ions.tar.xz)

## Where the current goes

The [parent analysis](../README.md) defines the matched epochs and the
common sphere of radius 1.36367 × 10¹³ cm. These rates are integrated
over that sphere at the first crossing of a mean hydrogen nuclei
density of 10¹⁹ cm⁻³ in the original central volume. Each grid uses
its own crossing time. Rates count reactions per second.

| Quantity | Run 100 | Run 101 |
|---|---:|---:|
| Saved net H₂ production | −4.922 × 10⁴⁷ | −6.122 × 10⁴⁷ |
| Saved HD production via D⁺ | −5.658 × 10⁵⁰ | −6.257 × 10⁵⁰ |
| Stationary neutral → ion loop | +5.661 × 10⁵⁰ | +6.261 × 10⁵⁰ |
| Stationary neutral → association loop | +1.599 × 10⁵⁴ | +1.789 × 10⁵⁴ |
| Stationary ion → association loop | +3.374 × 10⁴⁷ | +3.794 × 10⁴⁷ |
| Neutral → ion loop after changing only k55 | −2.774 × 10⁵⁰ | −3.080 × 10⁵⁰ |

A loop forms HD on the first path and destroys it on the second.
The neutral → ion loop cancels from **net** H₂ exchange. Its large
magnitude does not measure gas cooling. The saved ionic source includes
the instantaneous departure from stationarity. The full calculation
also includes ionization, recombination, H⁻ and photon channels.

## Fixed-reservoir calculation

Hold H, H⁺, H₂, temperature and the collider factor fixed. Use number
densities and the following first-order coefficients in s⁻¹.

| Reversible edge | Forward | Reverse |
|---|---|---|
| D ⇌ D⁺ | p = k50 H⁺ | q = k51 H |
| D⁺ ⇌ HD | u = k52 H₂ | v = k53 H⁺ |
| D ⇌ HD via neutral exchange | e = k54 H₂ | f = k55 H |
| D ⇌ HD via three-body association | a = m H | b = m K_HD |

At stationarity D⁺ = (p D + v HD)/(q + u). Substitution gives the
effective ion pair g = p u/(q + u), h = q v/(q + u). Write D = s(f+h+b)
and HD = s(e+g+a), choosing s to conserve D + D⁺ + HD. Then the three
currents in the table are s(eh−fg), s(eb−fa) and s(gb−ha).
The checker uses exact fractions of the supplied binary64 coefficients
and tests every node balance. It checks the directly saved ion densities
against the original checkpoints and the ionic source against the
independent shell replay. The underlying inputs retain finite precision.

For the neutral-only test set f = e/Q, with Q = B H₂/H and
B = K₂/K_HD from Titan's associations. In the second test also set
v = p u/(q Q). The neutral → ion current then vanishes exactly.
The two exchange paths together still carry `both_exchange` because
the saved hydrogen reservoir has H₂/(H²/K₂) between 0.999944 and
0.999981. Across all cells, these simultaneous changes reduce the
stationary share of D nuclei in HD by 7.23–36.39 percentage points.
The D⁺ population increases by a factor of 1.70–1.92.

Neither test establishes the correct physical quotient. The
[thermodynamic comparison](../../../../../../../../z19-wide/three-body/hd-cycle/coupled/README.md)
also questions Titan's association prefactor. No rate was changed in
the evolving cloud.

## How much of the net rate is resolved?

For each species separately, replace its stored fraction in every
sampled shell by the adjacent binary64 number below, then above,
the saved value. Use fresh copies, keep temperature and density fixed,
and evaluate the normal chemical source in the coupled residual.
Each evaluation uses the same saved clock and the full grid. These
are instantaneous chemistry diagnostics. They omit transport and
do not predict the result of a time step.

The signed D⁺ source spans both signs in 131 of 1,656 cells. No H₂
or HD source does. The `*_shift` columns sum the larger absolute
change in each shell times its volume. Divide by the absolute signed
net rate in the same sphere after interpolation to 10¹⁹ cm⁻³.

| Species | Run 100 | Run 101 |
|---|---:|---:|
| D⁺ | 41.5% | 41.9% |
| HD | 6.21% | 5.50% |
| H₂ | 0.00684% | 0.00842% |

These are two specific perturbations per species. They give no general
bound on coefficient, solver or discretization error. In particular,
the H₂ sensitivity is much smaller than the 24% difference between
the two grids. The sign of local D⁺ production alone is an unreliable
indicator of the direction of evolution near cancellation.

## Reproduce

Use the verification checkout, Python 3.12, h5dump and XZ.

```sh
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
(cd "$d/ions" && shasum -a 256 -c inputs.sha256)
for f in samples reactions ions/ions; do tar -xJf "$d/$f.tar.xz" -C "$w"; done
python3 -B test/test_ion_cycle.py
python3 -B test/check_inner_collapse.py --after 15 --through 19 --density-match "$w/data" "$w/report"
cmp "$w/report/ages.csv" "$d/ages.csv"
python3 -B test/check_inner_cycle.py "$w/data" "$w" "$w/report" "$w"
for f in cycle matched_cycle pools; do
  cmp "$w/report/${f}_ions.csv" "$d/ions/${f}_ions.csv"
done
```

To regenerate from both pinned Julia projects, use the
[original single-thread environment](../../README.md#reproduction),
including H, Z and LIT. Each run must also reproduce the original
reaction table exactly.

```sh
for n in 101 137; do
  solver=$H
  if [ "$n" = 137 ]; then solver=$Z; fi
  julia --startup-file=no --project="$solver" --compiled-modules=existing -t1 -O0 \
    test/inner_cycle.jl "$LIT" "$w/data/cloud$n" "$w/new$n.csv" "$w/charged$n.csv"
  cmp "$w/new$n.csv" "$w/cycle$n.csv"
  cmp "$w/charged$n.csv" "$w/ions$n.csv"
done
```
