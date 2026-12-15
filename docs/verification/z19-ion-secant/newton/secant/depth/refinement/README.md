# Fixed-state H₂ transport refinement

The [angular and frequency audit](resolution.csv) reproduces the
accepted level populations and escaping powers at the base settings.
For each snapshot gas and continuum inputs are frozen. Transfer and
level populations are solved again to the same 10⁻¹² tolerance.
Doubling frequency samples at one ray per shell changes the cooling
profile by at most 1.11 × 10⁻¹⁰ across these four states. Increasing
from two to eight samples per thermal width at four rays gives at
most 1.35 × 10⁻¹⁰. The differences below are much larger.

The [radial experiment](radial.csv) divides each shell into one, two
and four layers of equal projected area. Each layer inherits its parent
gas properties, continuum emission and extinction. Face velocities
sample the parent's linear velocity profile. Four, two and one rays
per layer preserve the same 400 impact intervals up to floating point
rounding. Changing layer count changes the velocity averaging along a
chord and the spatial representation of populations. The observer
frequency sampling stays fixed at two samples per thermal width.

| Run 63 step | More directions and frequencies | Four layers at fixed directions | Both changes vs original, two samples per width | Two to four layers |
|---:|---:|---:|---:|---:|
| 194 | −0.0183% | +0.0028% | −0.0156% | +0.0008% |
| 202 | −0.1275% | +0.0293% | −0.0981% | +0.0086% |
| 215 | −0.3241% | +0.2214% | −0.1034% | +0.0708% |
| 220 | −0.3331% | +0.3014% | −0.0327% | +0.0976% |

Entries are fractional changes in escaping H₂ power relative to
the starting configuration for each comparison. The first column
increases rays per shell from one to four and frequency samples
from two to eight. The second and fourth columns keep four rays
per parent. At 220 the signed effects mostly cancel. The shell
power difference summed in absolute value and normalized by the
original absolute power is 0.0701% for the combined change. The
largest radial-only change is in shell 52. The [layer sweeps](sweeps.csv)
close to better than 1.74 × 10⁻¹² in the normalized sum of absolute
discrepancies between local loss and luminosity divergence.

This resolves neither the coupled evolution on a finer hydro mesh
nor the limiting value of the transport integral. The quadrature
sensitivity is larger than the fractional change in escaping energy
in the [step 215 predictor test](../../predictor/README.md). Report
the effects separately. The nearly unchanged total power at 220
cannot justify relaxing the nonlinear convergence criteria.

## Reproduction

Use the [Run 63 environment](../../README.md), solver `7dafa1ed`
and a new OUT. The last two commands also work on the archived files
alone by setting both a and b to the folder containing this report.

```bash
p=docs/verification/z19-ion-secant/newton/secant/depth/refinement
d="$OUT/through220"
a="$OUT/angular"
b="$OUT/radial"
python3 -B scripts/cloud_prefix.py "$Y" 220 "$d" --extend
cmp "$d/prefix.sha256" "$p/through220.sha256"
"${j[@]}" scripts/line_refinement.jl "$TABLES" "$Y" "$d/prefix.sha256" "$a" 194 202 215 220
"${j[@]}" scripts/line_radial.jl "$TABLES" "$Y" "$d/prefix.sha256" "$b" 194 202 215 220
cmp "$a/profile.csv" "$p/profile.csv"
cmp "$b/shells.csv" "$p/shells.csv"
python3 -B test/check_line_resolution.py "$a" "$p/h2_stages.csv" | cmp - "$p/resolution.csv"
python3 -B test/check_line_radial.py "$b" "$a" | cmp - "$p/radial.csv"
```
