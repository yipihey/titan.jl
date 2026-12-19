# Do the accepted fluxes satisfy the thin radiation equation?

Check only interior faces where the optical-depth interpolation returns
exactly one. The radiation momentum equation there is algebraic at an
accepted endpoint. A saved state suffices to measure its remaining
defect. A measurement on the mixed or thick rows would require the
actual stage history.

For each frequency group let h be the signed flux factor from a new
formal continuum sweep. Let B be the incident dipole coefficient
T (dE_CMB/dT)/3 in that band. The code uses the area times

    defect = (F + u B) / c − h E_upwind

where E_upwind uses the left cell for h ≥ 0 and the right for h < 0.
The audit reconstructs this expression from the saved energy and flux,
gas velocity and fresh transport coefficients. It requires exact equality
to the corresponding unscaled solver row after multiplying by face area.
This checks the endpoint equation, with the solver's own opacity and
angular closure. It is not an independent transport solution. The audit
uses the continuum preparation pass. The H₂ transfer loss enters a
separate gas equation. No H₂ loss or time derivative was inferred from
an endpoint.

## Five paired trials

The [measurements](trials.csv) show why just screening |F| against cE
is insufficient. The table gives the largest absolute flux defect in
group 3 divided by the maximum group energy in each solution. Times
match within each row across these three trials. The scale experiment
changes the residual weights along with the correction measurement.
Changing only the latter reproduces the mask solution exactly.

| Proposal | Thin faces / 99 | Mask | Step only | Scale |
|---|---:|---:|---:|---:|
| 200 | 74 | 2.21e−3 | 2.21e−3 | 9.70e−7 |
| 148 | 86 | 4.34e−2 | 4.34e−2 | 5.00e−5 |
| 166 | 85 | 1.10e−1 | 1.10e−1 | 4.02e−5 |
| 195 | 74 | 7.16e−5 | 7.16e−5 | 5.88e−7 |
| 115 | 99 | 3.99e−3 | 3.99e−3 | 4.87e−3 |

At 166 the maximum absolute defect changes from 1.2344e−22 to
7.4610e−27 erg cm⁻³. Both the peak and the spatial distribution of
the band energy change. At 115 the normalized defect increases.
A smaller defect does not establish convergence of the group energy.
The rows labelled cloud-weight and ck include other clocks and serve
only as separate measurements.

## Early spectral cloud

The [first 130 steps](spectral.csv) of the [new run](../../../../../../../gain/coupled/long/README.md)
cover 64,428 qualifying faces across all six groups. All 12,870 group 3
interior samples were in the algebraic regime. The largest defect divided
by the group peak was 9.126e−5 at step 63. The largest locally normalized
value was 1.137e−4 at 121. The other bands each remained below 1e−9
relative to their respective peaks. These records cover an earlier
physical interval than the five proposals. They cannot demonstrate
improvement between revisions.

## Reproduction and columns

Use scripts/thin_flux.jl at 351c99f, Julia 1.12.6 with one thread
including BLAS, and empty output paths. Run in a shell supporting brace
expansion. The four directories under D are the independent trials at
1b85847, 5bbfa87, b1a9127 and 86dd911 respectively. They have the same
continuum residual. ORIGINAL is the a120310 run. SPECTRAL is the run
at 601792e. The two SOLVER paths point to b1a9127 and 601792e respectively.

```sh
julia --startup-file=no -O0 --compiled-modules=existing --project="$TRIAL_SOLVER" \
  scripts/thin_flux.jl "$ORIGINAL" "$D/flux-closure" \
  "$D"/cloud-{mask,scale,dmax,weight}/trial-{200,148,166,195,115}.h5 \
  "$ORIGINAL"/ck/ck_000000{115,148,166,195,200,342}.h5
julia --startup-file=no -O0 --compiled-modules=existing --project="$SPECTRAL_SOLVER" \
  scripts/thin_flux.jl "$SPECTRAL" "$D/spectral-closure" \
  "$SPECTRAL"/ck/ck_000000{001..130}.h5
```

Each output directory holds summary.csv and faces.csv. The
[hashes](output.sha256) include both. Peak, absolute defect and
target have units erg cm⁻³. Flux and bath (u B) use erg cm⁻² s⁻¹.
The local normalization is the maximum of the two adjacent energies,
|F|/c and |u B|/c. None of the qualifying samples had zero scale.
Indices start at one, face j lies between shells j−1 and j. The
two face indices identify maxima of absolute and locally normalized
defect respectively. Empty extrema indicate no qualifying faces.
