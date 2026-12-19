# Lyman–Werner radiation during the spectral collapse

A small local chemical contribution can coexist with large errors in
the radiation field. Steps 131–236 of the [pilot](../README.md)
include 49,317 interior equations to which the [algebraic endpoint
check](../../../../freefall/contraction/trace/flux/mask/scale/closure/README.md)
applies, including 10,452 in group 3. The [group summaries](summary.csv)
retain the other groups, including the counts of eligible faces.
This test omits boundaries and faces where the time-dependent radiation
momentum equation has nonzero weight.

## Failures of relative accuracy

The largest absolute discrepancy divided by peak group energy was
0.4652 in the 11.2–13.58993546844375 eV band, at step 215, face 68.
The [local data](examples.csv) give an upwind target of 2.327e−23 and
a stored flux divided by c of 5.89e−27 erg cm⁻³. The incident dipole
term was zero at machine precision. The preceding 130 steps had a
maximum discrepancy of only 9.126e−5 by the same measure. At 233 the
maximum local relative discrepancy was 1.048. For group 6 at 203 the
local relative discrepancy reached 0.113 despite a maximum discrepancy
relative to the group peak below 2e−19 over the interval. These
diagnostics have different denominators.

| Step | Newton rejections | GMRES iterations | Group 3 max defect / peak | Peak E₃ (erg cm⁻³) |
|---:|---:|---:|---:|---:|
| 204 | 2 | 904 | 4.46e−4 | 1.159e−22 |
| 206 | 1 | 419 | 0.0161 | 1.520e−23 |
| 215 | 0 | 54 | 0.4652 | 5.000e−23 |
| 232 | 1 | 868 | 0.00552 | 4.596e−22 |
| 233 | 0 | 112 | 0.0307 | 1.172e−20 |

The 12 steps with Newton rejections consumed 708 of 1,920 recorded
solver seconds and 5,288 of 12,447 GMRES iterations. The largest
relative-to-peak defect occurred without a rejection. The table cannot
identify the cause of rejected proposals since the radiation audit
samples only accepted states.

## Direct chemical contribution

The [joined records](lw.csv) use the signed, shielded group 3 reaction
rate from the explorer and all six H₂ channels. At every shell compute
the absolute value of the Lyman–Werner term divided by the sum of
absolute channel rates. This avoids dividing by nearly cancelling net
production. A shell with all rates zero has no ratio. Across the 10,600
active samples the largest share was 7.223e−7 or less, at the outermost
shell of step 131. The largest central share was below 3.46e−9.

In PrimordialNet the forward photodissociation rate per molecule is
bounded above at the stored state by 5697.042 times the band peak in
cgs units. This follows from the width of the configured band in Hz
and replacing the shielding factor by one. The largest endpoint bound
was 6.677e−17 s⁻¹ or less at step 233. Multiplying the bound by that
step duration gives 9.782e−6. This product is a scale estimate,
not an integrated probability or an error bound on a corrected solution.
The chemical source uses energy density, while the failed equations
relate the flux to the energy density. Changes in the radiation field
can propagate through the coupled solution. Future stellar UV sources
will require separate validation.

## Reproduction

Use the configuration, command and H₂ tables in the pilot report. Use
analysis revision 006dfef, Julia 1.12.6 with one thread and solver
601792e. THIN must be a new directory. The full face data in
faces.csv are regenerated from saved states.

```sh
julia -O0 --compiled-modules=existing --startup-file=no --project="$SOLVER" \
  scripts/thin_flux.jl "$RUN" "$THIN" "$RUN"/ck/ck_000000{131..236}.h5
python3 -B test/test_cloud_chemistry.py
python3 -B scripts/lw_budget.py "$RUN" "$THIN/summary.csv" > lw.csv
```

The [solver replay](trace/README.md) distinguishes failed iterations
dominated by the group 3 flux from those dominated by turbulence.
