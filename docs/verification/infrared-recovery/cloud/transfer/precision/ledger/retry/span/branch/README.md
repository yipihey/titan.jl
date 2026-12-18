# Run 99 from Run 98 step 1059

Follow the [same run through step 1131](../../../storage/run99/README.md)
or inspect the [offline energy tests](../../../storage/README.md) at matching times.

[24-step history](history.csv) · [Work and balances](cost.csv) ·
[Process status at 1083](status.toml) · [LW exposure estimates](lw.csv) ·
[Surface profiles](surface.csv) · [IR flux](flux99.csv) · [All groups](bands99.csv) ·
[Annuli](annuli.csv) · [Time refinement](grids.csv) · [Profile differences](changes.csv) ·
[Summary of differences](orders.csv) · [Checkpoints, logs and frames](branch.tar.xz)

## What reaches the edge?

All six groups carry positive net surface flux in the fixed cloud frame at
step 1083. The thermal CMB enters almost entirely in group 1. The infrared
energy density in the outer shell exceeds the background by 9.241e−12 of
the background. In the 25 checkpoints from 1059 through 1083 the minimum
temperature is above 262 K, and every shell has positive IR excess. A lower
bound at the CMB would be inactive on these samples. A replacement of the
incident field by a floor would change the problem even at high temperature.

| Group | Incoming CMB magnitude | Net outward flux |
| --- | ---: | ---: |
| 1, below 0.7551 eV | 500.2623 | 1.46008e−8 |
| 2, 0.7551 to 11.2 eV | 4.87e−62 | 2.54831e−10 |
| 3, LW | 0 | 5.43558e−16 |
| 4 | 0 | 1.91190e−15 |
| 5 | 0 | 4.89733e−22 |
| 6 | 0 | 2.39346e−24 |

Fluxes are in erg cm⁻² s⁻¹. Zeros denote underflow in binary64.
The second group agrees with the first Wien term integrated above
160.78 kT. The lower edge of group 3 is above 2,380 kT. This rules
out direct thermal CMB illumination as a significant LW source.

The [stage replay](../../../../../../../../../../test/hot_background.jl)
reproduces checkpoint 1083 from 1082 and recovers the actual radiation
boundary terms. In group 1 the gas-frame flux +0.02623172673 almost
cancels advection −0.01967378409 and pressure work −0.00655792803.
Subtracting these rounded numbers loses precision. Using the original
terms, the net differs from the angular power per area by 2.81e−18.
The table uses the solver's area-weighted sum for IR. The per-band
file adds the terms per area. The two summation orders differ by a few
units in the last place of the gas-frame flux. The two rows per group
refer to the trapezoidal mean and the BDF2 endpoint.

The origin is 283.46 light years away. Only 406,984.75 seconds
(4.71 days) separate the first protostar flag in Run 98 at step 576
and this measurement. Photons emitted near the origin after the flag
cannot yet have reached the cloud edge. The time-dependent IR group
and the steady H₂ line transfer have different propagation assumptions.
This timing check cannot validate the latter. The CMB temperature is
held fixed at its z = 19 value. The model does not include Compton
energy exchange in this run. Neither its omission nor the effect of a
changing cosmological background has been assessed by this comparison.

The H₂ line solver takes its own incident Planck intensity at each line.
In `src/hydro/ZoneResponse.jl`, the group 1 molecular emissivity retains
HD and drops analytic H₂ when the explicit solver is active. See the
[H₂ exchange tests](../../../../../../../../h2/exchange/README.md)
and the [HD comparison](../../../../../../../../z19-gravity-time/hd/README.md).
Treating HD with a group radiation energy remains an approximation.

![IR intensity and cumulative excess by projected radius](disk.svg)

The angular solution supports centrally concentrated **excess** light.
The central outgoing intensity is 65.5% above the CMB along a tiny
solid angle. Half the excess lies inside a projected radius bracketed
by 1.85e15 and 2.39e15 cm (124–160 AU). Inside 8.91e16 cm (5,956 AU)
the fraction is 95.16%. Rays that intersect the
current stellar surface at 1.117 solar radii cover a negligible
fraction of the projected area.
The projected radius describes the directions of arrival. Material
along one sight line can emit, scatter or absorb at many radii.

The [diagnostic](../../../../../../../../../../test/precision_annuli.jl)
reconstructs the outward excess at the end of the last segment of
each ray from its stage history and source. The shortest such segment
exceeds 4.5 million stage propagation lengths cθΔt. Its instantaneous
upstream transmission exp(−χℓ−ℓ/(cθΔt)) rounds to zero. The diagnostic
requires that condition and checks that the annuli recover the actual
angular target at both stages. Each excess intensity relative to the
bath is multiplied by cE_bath/4 and the annulus fraction of projected
area. The outer boundary admits zero incoming excess. This construction
avoids differencing two powers of about 500 per unit area.

In `annuli.csv`, j counts annuli from the axis. Inner and outer radii
are impact parameters. Density is for the corresponding tangent shell
in g cm⁻³, depth is ℓ/(cθΔt), and flux and cumulative are contributions
in erg cm⁻² s⁻¹ averaged over the entire boundary. The plot retains one
annulus per shell. The 50% bracket reflects that quadrature and does
not bound systematic error. In particular, this is a reconstruction
of an unresolved time history in a very wide outer cell. It cannot
establish the emission time or the accuracy of the physical light curve.

The background can be represented analytically. For constant isotropic
B the transfer equation for I − B uses source j − χB and zero incoming
departure. Titan already does this in the transient IR sweep. Keep
negative departures available and restore B in the pressure and material
terms. The [cool sphere benchmark](../../../README.md#can-a-uniform-floor-replace-the-incident-field)
shows the energy a floor can spuriously add. For the related distinction between radiative balance in a gas
and an imposed temperature limit, see [Johnson and Bromm, sections 2.4–2.5](https://arxiv.org/pdf/astro-ph/0505304#page=4).
Their optically thin HD example does not prescribe a transport
boundary for this calculation. The [matched replays](../README.md)
show that preserving small changes in hot material reduces solver work
with the same incident radiation. This leaves possible numerical errors
in the weak surface signal open.

## What advanced?

This experimental branch adds radiation and density remainders to a
fixed 101-shell model. All pre-existing physical fields and the controller
match the pinned parent at the join. The new words start at zero.
The changes affect subsequent numerical evolution. This is a branch,
separate from an unchanged-solver continuation or a flagship result.

The first 24 accepted TR-BDF2 steps advanced 31,733.20 seconds, with
893 GMRES iterations and no rejections. Summed step time was 574.71 s,
including compilation on a shared machine. Peak process memory was
3.24 GB. Central temperature rose from 43,160 to 45,035 K and the
surface mass diagnostic from 0.003664 to 0.003790 solar masses. The
last central density was 0.068315 g cm⁻³. Nuclear luminosity was zero.
The hydrostatic and surface masses use different shell criteria, and
their changes are sensitive to resolution.

The mass discrepancy is +1.07e13 g for 1.006e27 g of incoming material.
The sum of absolute step energy imbalances is 6.44e35 erg, or 1.03e−5
of the 6.26e40 erg of signed H₂ escape. The latter sets a scale for the
error. The sum of absolute continuum residuals before cancellation is
6.69e37 erg. These diagnostics do not establish local accuracy.
The sum of the maximum shielded LW exposure per step within the
shielding fit range is 9.05e−15 per molecule. Seventeen hot shells
are beyond that range throughout. This estimate cannot justify a
global relaxation of LW accuracy, especially in the hotter gas.

## What rejected the first longer step?

After resuming at 1083 the first rejection occurred at 1091. The
[error trace](peaks.csv) records the largest normalized contribution
in each family for **both** proposals. The [replay](../../../../../../../../../../test/precision_retry.jl)
starts from step 1090 in a fresh Julia process and instruments the
checksum-verified estimator. It reproduces the complete 1091 state,
one error rejection, zero Newton rejections and 69 GMRES iterations.
A fresh H₂ transfer replaces one cached reuse.

| Maximum | Proposed 2,957.29 s | Accepted 1,871.50 s |
| --- | ---: | ---: |
| He⁺ fraction, shell 6 | 1.59804 | 0.59597 |
| Density, shell 6 | 1.15730 | 0.43192 |
| Temperature, shell 6 | 0.58713 | 0.21843 |
| IR radiation energy, shell 32 | 0.002266 | 0.003786 |
| LW radiation energy, shell 15 | 2.478e−7 | 1.044e−7 |

The acceptance limit is 1.2 in units of the existing estimator with
relative tolerance 0.0003125. Only He⁺ exceeded it. Both radiation
midpoint checks passed. For the longer step, He⁺ went from 0.156402
through 0.157508 to 0.158633. Its change accelerated over the shorter
second part of the step. The [arithmetic check](../../../../../../../../../../test/check_precision_retry.py)
recomputes the logarithmic divided differences using the archived
weights and scales for gas temperature, density, chemistry and radiation.
The peak identifies the direct timestep constraint. Other processes
can influence the curvature through the coupled solution. No controller
settings were changed.

## Restart and time refinement

The unmodified continuation from the branch's initial checkpoint
reproduced each of the first five managed checkpoints in a fresh
process. The comparison checks every HDF5 dataset and solver decisions.
The two additional trajectories target each half and quarter of the
same five intervals. Every target is reached with both words of the
reference time. The controller can request smaller steps. The comparison
uses the actual step at each shared time.

The 2,531.17 s comparison took 5, 29 and 66 accepted steps. There
were no rejections. The extra substeps arose because capping a proposal
can reduce the next proposal, and some exact two-word clocks require
more than one representable duration. These costs apply to the offline
schedule. They are not the cost of an unconstrained production run.
The logarithmic ratios in `orders.csv` are descriptive. The actual
durations do not form a uniform 2:1 refinement series.

| Largest absolute difference at 1064 | Original vs half targets | Half vs quarter targets |
| --- | ---: | ---: |
| Temperature (K) | 0.455 | 0.00985 |
| Density (g cm⁻³) | 1.52e−6 | 3.28e−8 |
| H fraction in H₂ | 2.62e−6 | 5.65e−8 |
| IR energy density (erg cm⁻³) | 1.19e−4 | 6.13e−6 |
| IR gas-frame flux (erg cm⁻² s⁻¹) | 2.77e5 | 7.29e4 |

The largest IR flux difference between the finer runs over all five
comparisons is 8.68e4 erg cm⁻² s⁻¹ at face index 32 at 1061, or
1.38e−4 of the profile scale. It is an interior signal. Differences
diminish with refinement, yet the sum of absolute energy imbalances
divided by H₂ escape rises from 2.21e−5 to 1.66e−4 and 3.61e−4.
The signed imbalance also grows. This leaves an accumulation of
energy errors at shorter steps to investigate. No change to the
background or tolerance has been made to suppress that signal.

## Reproduce

Use the verification checkout containing this report. The audit
scripts are at `b55fb671646784652fc86a31aa342155797c0f0a`. Start from its
root with the shell environment in the [parent instructions](../README.md#reproduction)
and the extracted Run 98 archive in `$w`. The pinned inputs include
the archived parent state and the branch logs. Verification requires
Python 3.12, h5dump and h5diff. Use a fresh working directory.

```bash
b="$d/branch"
(cd "$b" && shasum -a 256 -c inputs.sha256)
tar -xJf "$b/branch.tar.xz" -C "$w"
tar -xOf "$d/../../run98.tar.xz" sample/clocks.csv >"$w/flag.csv"
python3 -B test/check_precision_branch.py "$w/cloud" "$w/branch" "$w/branch-check" 1083
python3 -B test/check_precision_grid.py "$w/branch" "$w" "$w/grid-check"
python3 -B test/check_precision_retry.py "$w/retry" "$b/peaks.csv"
python3 -B test/check_precision_surface.py "$w/branch" "$w/flag.csv" "$b" "$w/surface.csv"
python3 -B test/plot_precision_surface.py "$b/annuli.csv" >"$w/disk.svg"
cmp "$w/disk.svg" "$b/disk.svg"
for file in "$w/branch-check/"* "$w/grid-check/"* "$w/surface.csv"; do
    cmp "$file" "$b/${file##*/}"
done
```

For new solves set T to the precompiled Julia 1.12.6 solver checkout
at `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` and LIT to the same
verified v1 tables. Keep the single-thread environment in the parent
instructions. The following offline commands use archived inputs and
write to a new directory. Timings, memory and compilation vary.

```bash
u=$(mktemp -d)
jl=(julia --project="$T" --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" test/precision_annuli.jl "$LIT" "$w/branch" "$u/annuli"
for file in "$u/annuli/"*; do cmp "$file" "$b/${file##*/}"; done
"${jl[@]}" test/precision_retry.jl "$LIT" "$w/retry" "$u/traced"
cmp "$u/traced/peaks.csv" "$b/peaks.csv"
h5diff -q "$u/traced/trial-1091.h5" "$w/retry/ck/ck_000001091.h5"
"${jl[@]}" test/check_signed_cmb.jl "$u/signed.csv"
cmp "$u/signed.csv" "$d/../../signed.csv"
for p in 1 2 4; do
    "${jl[@]}" test/precision_branch_grid.jl "$LIT" "$w/branch" "$u/grid$p" "$p"
done
python3 -B test/check_precision_grid.py "$w/branch" "$u" "$u/comparison"
cmp "$u/comparison/changes.csv" "$b/changes.csv"
```

The original launch used a complete managed Run 98 at step 1059 as
RUN98. The archived slice is for offline replay. A new managed branch
needs the full writer metadata. Use a new destination.

```bash
(cd "$T" && bin/titan branch "$RUN98" --out "$u/new" --h2-tables "$LIT" \
    --compensated-exchange --compensated-density --steps 24 --snap 1 --every 1 --wall 1800)
python3 -B test/check_precision_branch.py "$w/cloud" "$u/new" "$u/new-check" 1083 --capture "$u/slice"
```

The later managed resume uses the same solver, with the following
additional step and wall limits. The 24-step history above stops at
1083. The archive also contains the inputs for the first retry at 1091.

```bash
(cd "$T" && bin/titan resume "$u/new" --h2-tables "$LIT" --steps 48 --snap 1 --every 1 --wall 1800)
```
