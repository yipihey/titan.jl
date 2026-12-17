# When can the faint Lyman–Werner field limit the solve?

The [candidate surface interval](../surface/README.md) extends these
measurements to 9,908 K. A one-part-per-million perturbation crosses
the gas heating tolerance scale at step 192.

[Steps 138–151](early.csv) · [Steps 152–171](later.csv) · [Cloud history](warm.csv) · [Saved continuation](warm.tar.xz) · [Early probes](early.tar.xz) · [Later probes](later.tar.xz)

Run 92 heats from 1481.6 K to 2808.5 K at the centre over these
34 endpoints. The first two densities agree within 1.2 parts per
million at step 171. The core still contains 2.006 solar masses in
complete central shells with xH₂ ≥ 0.5. Central xH₂ is 0.82979.
The last twenty steps cost 5,415 linear iterations including 1,285
on rejected attempts, and 242 H₂ transfers. The two segments join at
step 151 with identical checkpoints. The integrals reset at the join.

## Response to a prescribed field change

Double group 3 energy and flux together at each saved endpoint to
preserve the reduced flux. Repeat with a fractional change of 1e-6,
the numerical value of the Newton tolerance. Re-evaluate the local
sources with fixed gas and composition. For each shell sum absolute
changes in net specific heating across groups, including absorption,
emission and lines. Multiply by the step duration and divide by the
local acoustic scale cₛ² = (5/3) P/ρ. At each interior face use the
analogous radiation acceleration change times duration divided by the
smaller adjacent cₛ. This uses the solver's diagnostic scale.

| Maximum over shells or faces and all saved endpoints | 138–151 | 152–171 |
| --- | ---: | ---: |
| Unshielded forward dissociation rate × Δt | 4.404e-8 | 5.614e-8 |
| Shielded forward dissociation rate × Δt | 7.616e-15 | 1.476e-15 |
| Heating response, doubled field | 3.467e-17 | 1.487e-16 |
| Impulse response, doubled field | 3.225e-21 | 7.025e-22 |
| Heating response, +1 ppm | 3.464e-23 | 1.612e-22 |
| Impulse response, +1 ppm | 3.225e-27 | 7.025e-28 |

The largest shielded exposure is in shell 98 at step 138. The largest
heating response to doubling is in shell 29 at step 168. Different
locations can constrain each test. Removing shielding in a separate
implicit two-pair calculation at fixed coefficients changes xH₂ by at
most 2.04e-8 in these samples. This is a sensitivity test of the local
kinetics. The solver keeps the original shielding.

## Consequences for accuracy

The direct chemical and thermal effects of these perturbations are
small here. A uniform temperature cutoff or redshift switch would
needlessly assume that the hottest and most exposed regions coincide.
The [hotter 86-shell comparison](../../../lw-predictor/origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/README.md)
shows why chemistry alone fails as a criterion. At 9,932 K a change
of one part per million already gives a heating response of 1.39e-4
while the shielded forward exposure is only 2.65e-10.

The [time error study](../../growth/coupling/README.md) shows negligible
LW control of timestep growth in a preceding interval. For cheaper
Newton solves, test any proposed early exit against the *remaining*
H₂, heat and momentum tolerances in every shell at both stages.
Retain the residual, positivity and global conservation checks and
require a bound on transported error before relying on an inexact
field. Use the full solve when any test fails or is unavailable.
The [measured cost of relaxing only the weighted correction](../../../lw-predictor/origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/weak/README.md)
includes a twentyfold shift in peak LW energy. The present probes
do not bound errors between endpoints, nonuniform field changes,
transported flux, separate H₂ line refreshes or gas feedback.
No production tolerance was changed.

## Reproduce

Restore [the first slice](../pool/README.md) in `$work/run92` and use
the same solver C, LIT, single-thread limits and Python path. The checker
reconstructs the exterior H₂ column, shielding, forward exposure and
both clock components independently from the accepted checkpoints.

```bash
light=docs/verification/pressure-precision/exchange/lw
(cd "$light" && shasum -a 256 -c archive.sha256)
for name in warm early later; do tar -xf "$light/$name.tar.xz" -C "$work"; done
cmp "$work/run92/ck/ck_000000151.h5" "$work/warm/ck/ck_000000151.h5"
python3 -B scripts/cloud_molecular_history.py "$work/warm" "$work/warm/pin" | cmp - "$light/warm.csv"
for pair in run92:early warm:later; do
    name=${pair#*:}
    python3 -B test/check_native_lw_competition.py "$work/${pair%:*}" "$work/$name" | cmp - "$light/$name.csv"
done
```

To repeat the local probes from the checkpoints, use new output paths.

```bash
for pair in run92:early warm:later; do
    run="$work/${pair%:*}"
    name=${pair#*:}
    if [[ $name == early ]]; then lo=138; hi=151; else lo=152; hi=171; fi
    julia --startup-file=no -t1 --compiled-modules=existing --project="$C" -O1 \
        test/native_lw_competition.jl "$LIT" "$run" "$run/pin/prefix.sha256" "$work/new-$name" "$lo" "$hi"
    diff -qr "$work/$name" "$work/new-$name"
done
```

To regenerate the second slice run `python3 -B scripts/cloud_slice.py "$R92" 151 171 "$work/new-warm" --parent "$P92"`.
