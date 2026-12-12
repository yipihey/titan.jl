# Local molecular hydrogen production in a saved z = 19 trial

At the centre of the a120310 cloud the neutral three-body channel first
exceeds the H⁻ channel between steps 112 and 113. The [central
history](centre.csv) and [profiles](profiles.csv) give signed local
molecules cm⁻³ s⁻¹. Each channel includes its reverse reaction.
Positive values create H₂. The fractional abundance in the state is the
fraction of hydrogen nuclei in H₂. To convert its local time derivative
back to molecules, multiply by half the total hydrogen nuclei density.

| Step | Elapsed Myr | Central density (g cm⁻³) | H⁻ | Neutral three-body | Net |
|---:|---:|---:|---:|---:|---:|
| 112 | 3.93378 | 4.234e−18 | 3.788e−12 | 3.024e−12 | 7.157e−12 |
| 113 | 3.98579 | 5.544e−18 | 5.625e−12 | 6.275e−12 | 1.239e−11 |
| 169 | 4.31243 | 1.222e−16 | 2.344e−9 | 1.804e−8 | 2.001e−8 |

At step 169 the neutral channel contributes 90.18% of the central
net production. This ratio excludes advection and mixing. The raw
rates include both production and destruction so such a ratio need
not lie in [0,1]. The crossover is a bracket on a coarse trajectory.
It requires time and spatial refinement. It does not determine the
onset of optically thick cooling.

The [checks](checks.csv) include each source hash. Across 17,000
zones and times the largest gap between the sum of six contributions
and the solver rate, scaled by the sum of absolute contributions,
was 6.54e−16 or less. This checks accounting and units. It does not
independently test the rate coefficients.

## Reconstruction

Use d128e1e with the original managed run and a new output directory.
The replay reads each checkpoint, checks the time, step, configuration,
zone count, density, temperature and molecular fraction against the
original export and copies its profiles. It invokes the chemistry in
the residual at the saved endpoint. No integration, population solve
or update of an accepted state is involved.

```sh
julia --project=. --startup-file=no test/test_h2_sources.jl
julia --project=. --startup-file=no scripts/replay_h2_sources.jl "$CLOUD" "$OUT" 169
```

The complete numerical source table is written to sources.csv in Float64
precision. Of the 119,000 entries, 10,385 nonzero rates would round to
zero in raw Float32. For these seven fields the binary export stores
a signed Float32 fraction and a separate base-two exponent. Reconstruct
each rate as frac × 2^exp2. Only the fraction incurs Float32 rounding.
The browser performs this conversion before plotting, probing or exporting.

The 170 output frames retained the original 97 fields byte for byte and
all scalars. In Chromium the decoded values agreed with the original
source table to within 2⁻²⁴ relative error, the round-to-nearest limit
for 24 significant binary digits. All seven individual probe values
matched. The original live trial (48 plots) and saved replay (43 plots)
had zero measured layout shift for all three radial coordinates at
widths 375, 760, 1064 and 1300 CSS pixels. The smallest viewport used
emulated touch. Run the following with Playwright and Chrome available
and the URL selecting the saved replay.

```sh
node test/explorer_chemistry.cjs "$REPLAY_URL" "$OUT/sources.csv"
node test/explorer_hover.cjs "$REPLAY_URL"
```
