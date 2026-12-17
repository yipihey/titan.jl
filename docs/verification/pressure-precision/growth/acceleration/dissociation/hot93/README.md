# Extrapolation beyond 10,000 K

The [following step](../newton/README.md) shows why a large count
of LW residual maxima can coexist with a separate gas-energy failure.

[Stored steps](hot93.tar.xz) · [Radiation budget](heating.csv) · [LW perturbations](extrapolated.csv) · [Central rates](late.csv) · [One-spacing response](spacing.csv)

Run 93 continues from the [same step 186](../README.md). The centre
crosses the documented upper temperature of the H₂ shielding fit in
the next step. Ten shells lie outside the fit at 187. By 194 there
are fifteen, containing 4.23 × 10⁻⁶ of the cloud's H₂ molecules.
The centre still has 4.71% of its H nuclei in molecules. Treat these
samples as a numerical trajectory with an unvalidated hot radiation
model. No rate or solver setting was changed.

At 194 the largest shielded forward rate per molecule times Δt is
2.47 × 10⁻⁷, in shell 10 at 19,078 K. Restricting the comparison to
the temperature range of the fit gives 2.44 × 10⁻¹⁰. An imposed 10⁻⁶
fractional increase of the LW field at fixed material state gives a
maximum heating response of 12.58 in acoustic energy units over the
step. This sensitivity calls for a coupled check of radiation and
material energy. Inferring an actual heating error from the imposed
field change would require a separate estimate of the field error.

The sum of absolute stage radiation energy residuals in the worst
shell divided by total endpoint radiation energy in that shell is
5.25 at 187 and 27.61 at 194. Group 2 supplies the largest contribution
at 187–193 and group 4 at 194. At 194 the sum over all shells is
1.21 × 10⁻⁴ of H₂ energy escaping in that step. An integrated residual
can be large relative to instantaneous storage when the radiation
relaxation time is very short. The accepted gas checks alone cannot
establish convergence of these groups.

## Central H₂ response

[Raw samples](samples.csv) evaluate the full endpoint chemistry on
copies with either temperature or H₂ fraction changed by one Float64
spacing up or down. The original values reproduce the independently
stored net rate in all eight frames after the binary fraction is
rounded. The check verifies every neighbor with Python nextafter.
No perturbed state enters a timestep.

At 192 the endpoint chemical derivative of the central H₂ fraction
multiplied by Δt is −2.809. The immediately lower temperature gives
−0.362 and the next higher one −2.708. The actual change over the
step is −0.003282. The sign of the instantaneous rate is stable under
these four perturbations at every tested step. Its magnitude can
be extremely sensitive. Even the original derivative points toward
formation at 187–189 and 193 while each accepted abundance falls.
An endpoint derivative can neither represent the integral of a stiff
source nor determine its accuracy. The [export precision test](../README.md)
addresses a separate effect. A full assessment still needs the two
stage rates, conservative transport and refinement through this regime.

## Reproduce

From the verification checkout use the same solver J, table directory
LIT and single-thread environment as the preceding report. Restore the
preceding birth93 archive into work first.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/dissociation/hot93
for name in hot93 lw93; do
    folder="$d/../$name"
    (cd "$folder" && shasum -a 256 -c archive.sha256)
    tar -xkf "$folder/$name.tar.xz" -C "$work"
done
s="$work/hot93"
cmp "$s/ck/ck_000000186.h5" "$work/birth93/ck/ck_000000186.h5"
python3 -B scripts/cloud_hot_core.py "$s" --work | cmp - "$d/heating.csv"
python3 -B scripts/cloud_rate_precision.py "$s" | cmp - "$d/late.csv"
python3 -B test/check_native_lw_competition.py "$s" "$work/lw93" --report-extrapolation | cmp - "$d/extrapolated.csv"
python3 -B test/check_cloud_source_spacing.py "$s" "$d/samples.csv" | cmp - "$d/spacing.csv"
jl=(julia --startup-file=no -t1 --compiled-modules=existing --project="$J" -O1)
"${jl[@]}" test/cloud_source_spacing.jl "$LIT" "$s" "$work/neighbours" 187 194
cmp "$work/neighbours/samples.csv" "$d/samples.csv"
"${jl[@]}" test/native_lw_competition.jl "$LIT" "$s" "$s/pin/prefix.sha256" "$work/repeated" 187 194
diff -qr "$work/lw93" "$work/repeated"
```

The [mobile and desktop test](mobile.jsonl) verified the eight history
counts and shell flags in two exports at each width. With Playwright,
Chrome and a viewer serving Run 93, repeat with
`node test/explorer_lw_range.cjs "$VIEWER?run=run93&view=lw-range&step=194" "$d/heating.csv"`.
