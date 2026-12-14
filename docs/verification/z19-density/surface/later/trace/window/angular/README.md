# A steady infrared field can change with timestep

The [continuous comparison](../README.md) found a flux change during a
short step at face index 33. Here the medium stays fixed. The test
uses the same solver angular sweep, tangent symmetry, timestep stages
and chord lengths. It advances only the directional means. It omits
the coupled gas update and the redistribution that reconciles the ray
power with the evolved moment equation.

## Frozen Run 57 calculation

At checkpoint 259 recompute the continuum extinction χ and net source
q for the IR field above the isotropic bath. Freeze every contribution,
including work, scattering and molecular exchange. The dry residual
loads the same verified CIA and H₂ tables as the managed solver. The
[four step sequences](frozen.csv) use the durations of the continuous
comparison. Each starts once with the checkpoint history and once
with a stationary field computed independently. Neither trial writes
simulation state.

For a segment of length L with uniform coefficients, a stationary ray
satisfies dI/ds = q − χI. With incident intensity J and S = q/χ the exit
is S + (J − S) exp(−χL). The segment mean is
S + (J − S) [1 − exp(−χL)]/(χL). The transparent limit gives J + qL
and J + qL/2. Integrate along each chord at increased precision, then
store high and low words. The largest normalized shell balance defect
is 1.61e−16. Its denominator sums the magnitudes of the two face
powers and the separate emission and extinction terms. This checks
the steady solution on the discrete disk.

| Timestep sequence | Last duration (s) | Final ray flux relative to steady, minus one | Inner energy change from steady | Outer energy change from steady |
|---|---:|---:|---:|---:|
| Original | 5011.52 | −0.0386% | +0.0748% | +0.0991% |
| Retry | 775.13 | −0.3611% | +0.5509% | +0.6841% |
| Half | 2505.76 | −0.0766% | +0.1473% | +0.1945% |
| Quarter | 1252.88 | −0.1527% | +0.2939% | +0.3888% |

The table starts in the stationary field. The last retry step alone
changes the formal ray flux by −0.319% and the adjacent energies by
+0.469% and +0.576%. Starting from the archived history gives the
same rounded changes. The corresponding coupled changes were −0.308%,
+0.452% and +0.602%. These have similar scales. The formal flux is
lab-frame power divided by area. The checkpoint stores comoving flux.
The optical depth used for the first moment constraint is 0.10987
at the starting face and its thin-limit weight is 0.999987. This
experiment cannot assign the entire coupled difference to transport.

Flux is in erg cm⁻² s⁻¹, energy density in erg cm⁻³ and directional
intensity in 4πI/c units. The fixed face radius is 6.282e12 cm.
The minimum intensity includes the bath. The scalar and directional
storage check in the parent directory remains a separate test.

## What happens along one ray?

The implicit source includes the previous half-chord mean divided by
the stage light travel distance. Even in a stationary medium, the old
intensity varies along that path. Replacing it by its mean changes
the source seen along the path. Short steps increase this term. The
[unit sphere](uniform.csv) has χR = 1, unit source function and zero
incoming intensity. With cΔt/R = 1/8 the edge flux changes by −0.958%,
−0.373% and −0.138% at 32, 64 and 128 shells. Each starts from its own
stationary disk solution.

The [single ray](chord.csv) holds angular quadrature fixed. Unit
area, path −1 to 1, χ = 1 and q = 1 only in the middle half give
steady outgoing power divided by c of (1 − exp(−1)) exp(−1/2).
Dummy rays with zero area fill the triangular layout. They carry no
power. At 16 steps over cΔt = 1/4, increasing the stored means per
half ray from 32 to 64 to 128 reduces absolute power error from
0.00534 to 0.00181 to 0.000509. At 128 segments, using just one
step gives a smaller steady error of 0.0000324 but a larger turn-on
error. With an initially dark ray no radiation can yet escape.
The spurious edge power falls from 0.000885 to 1.17e−14 with
16 steps. A timestep change alone cannot resolve both limits.

## Rejected trial

For a prescribed source, subtract its steady solution, advance the
difference with zero source and restore the solution. This preserves
a steady field exactly. The [turn-on test](switch.csv) starts with
a dark unit sphere, χ = 1 and unit emission inside radius 1/2. At
ct = 1/4 the causal front is at 3/4, and the exact integrated energy
is the emitting volume times 1 − exp(−1/4). The outer error is the
volume integral of absolute energy density beyond the front divided
by that exact energy. The total error is signed and normalized by
the same quantity.

At 128 shells and 16 steps the subtraction trial gives a minimum
directional mean of −0.000471 and edge power divided by c of
−0.000332. The unmodified sweep gives zero and +5.32e−16. The
test explicitly checks this counterexample. Discard the subtraction
trial. No intensity clipping, source modification or production
solver change was made. A future discretization needs to preserve
the balance, positivity and changing-source behavior together.

The [subsequent reconstruction tests](reconstruction/README.md)
recover steady fields using one stored mean per segment and check
changing sources, endpoint rejection and the coupled response of
Run 57 on matching clocks.

## Reproduce

Use the [parent setup](../README.md) with solver 900a318f and the
four sequence files. Only the checked-in CSV files are required for
the durations. Use a new directory for results.

```bash
f=docs/verification/z19-density/surface/later/trace/window
a="$OUT/stationarity"
mkdir "$a"
"${j[@]}" scripts/cloud_ir_stationarity.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$f" "$a/frozen.csv" 259 33
cmp "$a/frozen.csv" "$f/angular/frozen.csv"
for pair in stationarity:uniform subtraction:switch chord:chord
do
  "${j[@]}" "test/check_ir_${pair%:*}.jl" > "$a/${pair#*:}.log"
  sed '/^Test Summary/,$d' "$a/${pair#*:}.log" | cmp - "$f/angular/${pair#*:}.csv"
done
```
