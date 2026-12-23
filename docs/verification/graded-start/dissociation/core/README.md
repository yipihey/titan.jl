# The hot core has an unresolved chemical source

The [increment experiment](increment.md) recovers a stable conditional
H₂ budget in the same two intervals. It leaves the original runs unchanged.
The [shell 62 audit](retreat/README.md) extends this check to the
H₂-limited endpoints of Run 108 and separates advection from chemistry.

**Do not interpret the reported net H₂ rates as measured formation,
destruction or heating in this regime.** Time refinement stabilizes the
abundance while the integrated source changes sign. Both cloud runs
remain experimental. The gas energy equation and the equilibrium
composition need independent checks before relying on this evolution.

## Same density in the same central volume

Use the first sphere of Run 106 (radius 1.6118792043e9 cm) and both
corresponding shells of Run 107. Interpolate extensive quantities
between bracketing checkpoints before taking ratios. The clocks differ.

| Hydrogen nuclei/cm³ | Fine crossing earlier (s) | T coarse / fine (K) | xH₂ coarse / fine | Net source coarse / fine (molecules/s) |
|---|---:|---:|---:|---:|
| [10²¹](inputs21.csv) | 260966 | 13859 / 14097 | 0.05768 / 0.05468 | +3.21e44 / −6.15e44 |
| [10²²](inputs22.csv) | 287612 | 29732 / 30010 | 0.05151 / 0.04990 | +2.50e47 / −4.60e47 |

The [central](central21.csv) [values](central22.csv) and radial profiles
at [10²¹](profile21.csv) and [10²²](profile22.csv) use instantaneous
checkpoint sources. Opposite signs alone could result from different
evolution. The step replays test the equation on each mesh separately.

## Direct residual test

Replay steps 638 and 636, respectively, across the 10²² crossing.
Each unrefined replay must reproduce its original endpoint. Subdivide
each interval into two and four steps with identical final clocks on
that mesh. Compare the first 18 coarse shells to pairs of fine shells.
The two grids cover different durations, 1845.39 and 1410.69 seconds.

For each stage, read the unscaled H₂ continuity residual from the
assembled equation. Integrate it with the same TR-BDF2 weights as the
chemical source, advection and mixing. The inner flux is zero at r = 0.
Sum in mass units before dividing by the final gas mass. The normalized
tracer residual minus the starting fraction times the normalized gas
mass residual is the closure term in the fraction budget.

| Grid | Substeps | Central ΔxH₂ | Chemical contribution | Closure | ΔxH₂ minus transport |
|---|---:|---:|---:|---:|---:|
| 101 | 1 | −9.787e−5 | +1.87609 | −1.87618 | −9.264e−5 |
| 101 | 2 | −9.751e−5 | −8.91333 | +8.91323 | −9.226e−5 |
| 101 | 4 | −9.742e−5 | +2.01051 | −2.01061 | −9.216e−5 |
| 137 | 1 | −1.131e−4 | −1.54140 | +1.54129 | −1.098e−4 |
| 137 | 2 | −1.128e−4 | +6.49916 | −6.49927 | −1.094e−4 |
| 137 | 4 | −1.127e−4 | +0.76946 | −0.76957 | −1.093e−4 |

In the [full budgets](budget.csv), the gas mass gap divided by final
mass stays below 3e−16. The direct residual explains the H₂ closure
to within 2e−15 in fraction units. On the original steps, absolute
closure exceeds absolute ΔxH₂ in 15 and 16 of the 18 matched shells.
The last column measures the source required for conservation. It
includes numerical error and cannot independently validate the rates.

The solver normalizes each species residual by a Jacobian row scale.
For very fast reactions, a small scaled residual can coexist with a
large imbalance in units of transported abundance. Further work must
separate the representable rate precision from the stopping criterion.
The offline 32-ulp gross-scale check detects inconsistent reconstruction
of the recorded residual. It does not define an acceptable physics error.

## Adjacent representable states

The [coarse](coarse/ulp.csv) and [fine](fine/ulp.csv) probes use the
right checkpoint of each bracket from 10¹⁹ through 10²². Evaluate the
local endpoint source m dxH₂/dt in g/s, holding all other input fields
fixed. The three columns lower, base and upper refer to the adjacent
smaller, saved and adjacent larger Float64 values of the named input.
Each unperturbed result at 10²² exactly reproduces the last BDF source
of its parent step. The two fine cells are tested separately.

At 29887.836 K in the first coarse shell, increasing T by one Float64
spacing (3.64e−12 K) changes the source from +1.46e24 to −1.23e23 g/s.
In the first fine shell, decreasing T by one spacing changes it from
−7.94e21 to +1.91e23 g/s. These are probes of sensitivity to the
representation of state, not physical perturbations. They do not separate
arithmetic error in the rate evaluation from actual sensitivity to T.
Tightening the solve alone cannot establish a reliable sign.

## Does higher precision recover the source?

There are two separate effects. First, the arithmetic can change the
sign. The [coarse](coarse/channels.csv) and [fine](fine/channels.csv)
probes reproduce all six Float64 reaction channels and the net source
exactly before promoting molecular calculations to 128 and 256 bits.
They retain the saved state, incoming radiation, shielding column, metal
electron contribution, rate tables, model constants and branch decisions
at their available precision. This tests the molecular calculation only.
The sum column recomputes just the final addition in wider arithmetic.
Rates are in molecules cm⁻³ s⁻¹. The forward column is the forward
neutral three-body rate before subtracting dissociation.

At step 638, the neutral forward rate is 8.55e32. The net neutral
channel contributes +4.49e27. HD exchange contributes −1.07e28 and
nearly cancels the combined formation channels. Merely widening the
final sum leaves the total at +1.86e19, while wider molecular
arithmetic yields +2.60e19. The two wider runs agree when rounded to
Float64 for all twelve sampled cells. At steps 573 and 636 in the
first fine cell the wider calculation changes the sign. The adjacent
temperature sign flips at the 10²² crossing disappear in wider arithmetic.

Second, even a precisely evaluated source is very sensitive to the stored
state. Vary only xH₂, allowing neutral H to follow hydrogen conservation.
At fixed temperature, radiation and other abundances solve for zero
net H₂ production, then for the mean source required by the observed
step. The latter sets a scale, not a claim that the instantaneous
endpoint rate should equal the mean. The scalar roots are offline
diagnostics. They do not impose equilibrium or modify any state.

| Grid and shell | Distance to zero source (Float64 spacings) | From zero to required source (spacings) |
|---|---:|---:|
| [101, shell 1](coarse/roots.csv) | +83.420 | 0.000818 |
| [137, shell 1](fine/roots.csv) | +55.172 | 0.001244 |
| [137, shell 2](fine/roots.csv) | −4.032 | 0.001225 |

Each pair of solutions rounds to the same Float64 abundance. Both
precision settings and a separate centered slope check agree. The
root calculation uses a local slope and four correction passes, with
a final residual check against one Float64 relative spacing of the
initial source. Earlier crossings use zero as the only target. The
result motivates testing an independently represented reaction increment
in the coupled equations. Reconstructing rates from saved fractions
alone cannot distinguish these two solutions.

## Reproduction

Use the original projects, inputs and single-thread settings from the
[parent study](../README.md) and an empty OUT. Recordings include the
accepted stages and exact time brackets. The scripts leave the live
simulations unchanged.

```sh
for n in 21 22; do
  python3 -B scripts/graded_density_pair.py "$F" "$J" "$OUT/$n" "$n"
  python3 -B scripts/graded_dissociation.py profile "$OUT/$n/matched.csv" "$n" > "$OUT/profile$n.csv"
  cp "$OUT/$n/inputs.csv" "$OUT/inputs$n.csv"
  awk -F, 'NR==1||$2==1' "$OUT/$n/matched.csv" > "$OUT/central$n.csv"
done
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_front.jl "$LIT" "$F" "$OUT/coarse" 638 1 18
julia --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/graded_front.jl "$LIT" "$J" "$OUT/fine" 636 1 36
python3 -B scripts/graded_dissociation.py core "$OUT/coarse" "$OUT/fine" > "$OUT/budget.csv"
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_ulp.jl "$LIT" "$F" "$OUT/coarse/ulp.csv" 545 570 599 638
julia --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/graded_ulp.jl "$LIT" "$J" "$OUT/fine/ulp.csv" 547 573 601 636
julia --project="$SRCF" --startup-file=no --compiled-modules=existing scripts/graded_precision.jl "$LIT" "$F" "$OUT/coarse/channels.csv" 545 570 599 638,-1.9987567761831436e19
julia --project="$SRCJ" --startup-file=no --compiled-modules=existing scripts/graded_precision.jl "$LIT" "$J" "$OUT/fine/channels.csv" 547 573 601 636,-3.9512880451006275e18,-2.711170572815826e19
for grid in coarse fine; do
  mv "$OUT/$grid/channels.csv.balance" "$OUT/$grid/roots.csv"
done
python3 -B test/test_graded_dissociation.py
```

The comma-separated arguments after each last step are per-cell tracer
sources in g/s. The test derives them independently from the original
step in front.csv by subtracting the integrated inflow and mixing from
the change of m xH₂ and dividing by duration. Conversion to molecular
units uses the endpoint hydrogen number density divided by twice the
endpoint mass.
