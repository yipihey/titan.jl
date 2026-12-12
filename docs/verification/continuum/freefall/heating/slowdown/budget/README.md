# End of the 342-step control budget

The a120310 trajectory reached 4,334,731.145 years. The second
invocation exhausted its 256-step budget after the first reached its
time target in 86 steps. This is a cloud checkpoint. There was no
identified protostar or nuclear luminosity. Keep it separate from
the trials with the revised continuum and inflow energy accounting.

The [last 57 steps](solver.csv) advanced 7.468 years in 885.36 solver
seconds with 6,011 GMRES iterations, 13 Newton rejections and no
error rejections. Step 294 fell back to backward Euler and 295–297
used backward Euler recovery. The zero in the error column at 294
is a missing estimate. Over steps 195–342, the run advanced only
14.981 years in 2,443.35 solver seconds despite reaching step 194
in 6,001.51 solver seconds. These sums include cold compilation
inside the solver and exclude recording and supervisor time.
The continuation process peaked at 6,572,261,376 resident bytes.
Disk use was 32 MiB for 343 checkpoints and 13 MiB for the export.

At the [endpoint](diagnostics.csv), the [centre](centre.csv) was
1,393.46 K and 1.21743e−15 g cm⁻³. The density maximum remained
off-centre in shell 42 at 2.48008e−15 g cm⁻³ and 684.08 K.
The central convective heating and H₂ loss were respectively
36.71 and 35.93 erg g⁻¹ s⁻¹.

The [force moments](forces.csv) use interior faces of the 65 shells
before the first drop below 75% of central density. This contour
defines a diagnostic window only. Normalizing by the absolute gravity
moment gives −1 for gravity, +0.92935 for pressure, −0.14431 for
advection and −0.21496 overall. The radiation and viscosity terms are
below 2e−13 on this scale. The cloud is out of hydrostatic balance.
The final timestep is 0.000707 of the central free-fall time.

The [signed imbalance](conservation.csv) over 286–342 was −2.6912e40
erg against 1.26009e43 erg of escaping H₂ energy. Over 1–342 the
corresponding ratio was −2.10935%. These are uncorrected sums of the
stored ledger using the original inflow convention. See the
[line iterations](h2_stages.csv) and [checkpoint hashes](checkpoints.sha256).

Reproduce the [original continuation](../README.md). Select inclusive
steps 286–342 from each CSV, treating the diagnostic step as numeric.
Run the profile commands in the verification checkout.

```sh
python3 scripts/cloud_centre.py "$RUN" 286 342 > centre.csv
python3 scripts/force_window.py "$RUN" 286 342 > forces.csv
(cd "$RUN" && shasum -a 256 -c "$REPORT/checkpoints.sha256")
```

The [offline replay](replay.md) verifies new face diagnostics against the original saved states.
