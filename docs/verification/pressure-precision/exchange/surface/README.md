# Run 92 reaches the candidate accretion surface

[History](surface.csv) · [Heating and dissociation](surfaceprobe.csv) · [Force balance](forces.csv) · [Selected faces](selected.csv) · [Fixed-radius inflow](inflow.csv) · [Spatial scales](resolution.csv)

The native protostar flag first turns on at step 191, about 4,351,529.875
Julian years from the initial cloud. The bracket from step 190 to 191
lasts 32,792 s. The saved milestone agrees with the entire checkpoint.
At 191 the central H₂ fraction falls to 0.2001 from 0.2551. At both
samples the density exceeds 1e-4 g cm⁻³. The first sample below the
native 0.25 molecular threshold also satisfies the velocity jump test.
These thresholds belong to the diagnostic. The crossing alone cannot
establish that a persistent hydrostatic protostar has formed.

| Step | Central T (K) | Surface (R☉) | Shock candidate (R☉) | Surface mass (M☉) | Flux at sampling face (M☉ yr⁻¹) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 191 | 7,441 | 1.873 | 2.425 | 0.0009034 | 0.1995 |
| 192 | 8,303 | 1.873 | 2.425 | 0.0010577 | 0.2124 |
| 193 | 9,908 | 1.446 | 1.873 | 0.0008925 | 0.2500 |

Face numbers here count from the first shell's **outer** edge.
The selected surface moves from face 18 to 17 at step 193. The mass
inside the old radius grows by 0.00022118 M☉. The newly excluded
shell contains 0.00038639 M☉. Together they account for the apparent
decline of 0.00016520 M☉. Inside the new radius mass also grows, by
0.00019450 M☉. The mean inflow through the old radius over this
step is 0.2401 M☉ yr⁻¹. The tabulated flux above is instantaneous
and evaluated two faces outside the selected surface. The density
average used for the explorer's surface inflow estimate gives 13–15%
higher values than the solver mass flux there.

## Pressure support and resolution

At these three samples the Mach 0.1 region ends at face 10, at
0.237 R☉. The maximum absolute imbalance of pressure including
turbulence, gravity and radiation relative to gravity in that region
rises from 4.57% to 5.94%. It occurs at face 1. Pressure plus
radiation exceeds the weight there, but the velocity derivative
including advection and changing dual mass is still inward.
The accepted durations are 1.36–1.81 times the estimated sound
crossing time of this inner region. The [time refinement](time/README.md)
reproduces the selected faces at all three clocks. The force
imbalance persists on the quarter steps.

The central uniform-gas Jeans wavelength spans 162 to 132 first
shell widths. At the selected surface the local ratios are only
14.6, 14.2 and 14.6. The calculation infers sound speed from the
stored Mach number and checkpoint velocity. A large Jeans ratio
does not establish resolution of a shock. The one-face shift changes
the reported surface radius by 23%. Temporal and spatial refinement
should compare forces, fixed-radius mass and shock structure.

## The LW accuracy requirement changes during the crossing

Use the [same frozen gas perturbations](../lw/README.md) on the next
22 endpoints. The columns give independent maxima over the grid.
The last two use the change in specific heating times Δt divided by cₛ².

| Step | Shielded forward rate × Δt | Heating, doubled LW | Heating, +1 ppm LW |
| --- | ---: | ---: | ---: |
| 187 | 4.40e-15 | 1.46e-7 | 1.66e-13 |
| 190 | 3.93e-13 | 7.98e-4 | 7.95e-10 |
| 191 | 4.06e-12 | 0.0501 | 5.01e-8 |
| 192 | 2.10e-11 | 1.20 | 1.20e-6 |
| 193 | 4.12e-10 | 182 | 1.82e-4 |

The one-part-per-million perturbation exceeds the gas coupling scale
of 1e-6 by step 192. At 193 group 3 absorption dominates the heating
response in the first shell. The small shielded exposure peaks in
shell 5. Without shielding the maximum forward rate times duration
would be 9.57e6. Titan uses an exterior molecular column. Its
applicability to locally generated radiation remains uncertain.

A chemistry-only test would miss this thermal constraint. Recheck
heating and transported flux at every stage before accepting an
inexact LW correction. These frozen perturbations do not estimate
the true error of the converged field. The probe stops at step 193
because the next central temperature, 11,085 K, exceeds the 10,000 K
range documented for `h2_lw_shield` in the solver's AtomicData.jl.
The continuing run extrapolates that function. No switch was added.
The [next interval](heat/README.md) quantifies the molecular inventory
outside this range and checks the continuum energy residuals.

## Reproduce

Use the [same verification environment](../pool/README.md), including
C at 3895325d735670db142475bf27c3ce3c587420d8. Restore
[the preceding interval](../lw/README.md) and the
[step-zero archive](../../../lw-predictor/origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/managed/README.md)
in `$work`. The three archives supply [checkpoints and milestones](surface.tar.xz),
[perturbations](surfaceprobe.tar.xz) and [face measurements](faces.tar.xz).

```bash
s=docs/verification/pressure-precision/exchange/surface
(cd "$s" && shasum -a 256 -c archive.sha256)
for name in surface surfaceprobe faces; do tar -xf "$s/$name.tar.xz" -C "$work"; done
d="$work/surface"
o="$work/faces"
cmp "$d/ck/ck_000000171.h5" "$work/warm/ck/ck_000000171.h5"
h5diff -q "$d/ck/ck_000000191.h5" "$d/milestones/protostar_criterion.h5"
h5diff -q "$d/ck/ck_000000192.h5" "$d/milestones/surface_mass_0.001.h5"
python3 -B scripts/cloud_molecular_history.py "$d" "$d/pin" | cmp - "$s/surface.csv"
python3 -B test/check_native_lw_competition.py "$d" "$work/surfaceprobe" | cmp - "$s/surfaceprobe.csv"
python3 -B scripts/cloud_resolution.py --initial-root "$work/managed/z101" "$d" 186 187 188 189 190 191 192 193 | cmp - "$s/resolution.csv"
python3 -B test/check_cloud_surface.py "$o" "$d/pin/diagnostics.csv" | cmp - "$s/selected.csv"
python3 -B test/check_cloud_surface.py "$o" "$d/pin/diagnostics.csv" --balance | cmp - "$s/forces.csv"
python3 -B scripts/cloud_accretion_window.py "$o" 191 192 193 | cmp - "$s/inflow.csv"
```

Repeat the local residual evaluations on copies of the pinned states.

```bash
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" -O1 \
    test/native_lw_competition.jl "$LIT" "$d" "$d/pin/prefix.sha256" "$work/new-probe" 172 193
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" -O1 \
    scripts/cloud_surface.jl "$LIT" "$d" "$d/pin/prefix.sha256" "$work/new-faces" 186 193 35
diff -qr "$work/new-probe" "$work/surfaceprobe"
diff -qr "$work/new-faces" "$o"
```

To regenerate the slice run `python3 -B scripts/cloud_slice.py "$R92" 171 193 "$work/new" --parent "$P92"`
and copy the two indicated milestone files from the original run
into `$work/new/milestones`.
