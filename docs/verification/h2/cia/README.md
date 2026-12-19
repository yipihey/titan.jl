# H₂ collision-induced absorption in a coupled cloud

**Run 39 does not contain this continuum.** The multigroup v2 operator
returned zeros for these three binary coefficients. Neither the historical
stellar LTE opacity table nor the 231 discrete lines supplied them.
Solver `73ebc3b07c20d0748f113eddfe19271d70e0be68` restores the v1 treatment
as an explicit cloud option. It makes a small difference early in the
collapse. At high density it can change central heating substantially even
when the total escaping line power changes very little.

## What enters each equation

The [data loader](../../../../scripts/cia_inputs.jl) checks all four
[SHA-256 values](tables.toml). Use the three main 2011 files at
[HITRAN](https://hitran.org/cia/), plus
[Borysow, Jørgensen & Zheng (1997)](https://adsabs.harvard.edu/pdf/1997A%26A...324..185B)
for the high-temperature H₂–H₂ dependence. The distribution identifies
[the table](http://www.astro.ku.dk/~aborysow/programs/cia_h2h2.dat).
Keep external data under the paths listed in the manifest. The original
[continuum implementation](../../../../archive/julia/ContinuumOpacity.jl)
specifies the pair conventions and interpolation.

| Pair | Temperature coverage (K) | Wavenumber coverage (cm⁻¹) |
|---|---:|---:|
| H₂–H₂ | 200–3000 | 20–10000 |
| H₂–He | 200–9900 | 20–20000 |
| H₂–H | 1000–2500 | 100–10000 |

For each pair multiply k in cm⁵ by both number densities in cm⁻³.
Use n(H₂)² for H₂–H₂. The result is true absorption per cm including
stimulated emission. Use linear interpolation in wavenumber and kelvin.
Each pair is zero outside its spectral support. For H₂–H₂ above 3000 K,
multiply the last HITRAN spectrum by the Borysow ratio to 3000 K at the
same wavenumber where available, through 7000 K. The amagat conversion
cancels. At the remaining temperature limits freeze the coefficient as v1
did. This avoids extrapolating a slope with no supporting data. It can
bias cool gas and dissociating gas. The coefficients are thermal even
when the coolant abundances are out of equilibrium.

The [solver](../../../../src/opacity/CollisionInduced.jl) holds only a
projection onto the quadrature and transition frequencies. On the
six-group cloud this costs 4,340,512 bytes. The full HITRAN files total
172,549,993 bytes. Each temperature block is read separately at startup.
The configuration stores the manifest identity. A continuation requires
matching data. Missing data cannot silently fall back to the old path.

* The Planck and energy means use the gas-temperature Planck shape and
  include this thermal absorption once. Its emission obeys Kirchhoff's law.
  The harmonic mean uses total extinction at the existing Rosseland nodes.
* The ray solver gets the background **before** the binary mean is
  added. At each transition add α_ν and α_ν B_ν(T) to extinction
  and emission. The ray solver transports the excess over the
  continuum-only solution, as in the [line energy audit](../exchange/README.md).
  This avoids both double counting and subtracting two large thermal
  coefficients to recover a small background.
* The 756 [archived coefficient comparisons](v1.csv) agree to at most
  2.23e−16 relative error. The [quadrature test](quad.csv) measures
  individual pair means at 15 temperatures from 54.5 through 9000 K.
  The old IR nodes alone differ by up to 17% from a fine spectral
  integration. GL8 panels no wider than 200 cm⁻¹, split at data limits,
  reduce the largest sampled relative difference to about 0.012%
  against 8 cm⁻¹ panels. This choice limits the extra integral to
  816 nodes across the two affected groups. It does not certify the
  Rosseland mean, particularly near transparent windows.

## Fixed-state results

[Zone data](zones.csv) evaluate continuum emission and absorption using
the saved group energies, without re-equilibrating gas or radiation.
Optical depth here sums Planck-mean binary absorption times radial width
from the regular centre to the surface. Positive cooling removes energy.
The last two rows use older, independent test fixtures.

| Profile | Central T (K) | IR optical depth | Central continuum cooling (erg/g/s) |
|---|---:|---:|---:|
| Run 39, initial | 174.82 | 1.93e−23 | 6.82e−16 |
| Run 39, step 84 | 177.59 | 9.37e−18 | 2.05e−12 |
| Run 39, step 147 | 751.22 | 1.72e−11 | 3.73e−5 |
| Run 39, step 221 | 818.75 | 1.65e−10 | 2.86e−4 |
| Dense | 2292.87 | 37.2 | 1.87e5 |
| Bounce | 6803.46 | 1.32e7 | 14.4 |

At step 221 the H₂–H contribution, evaluated below its temperature
range, supplies 92.8% of central IR binary absorption. The total
additional cooling is about 1e−5 of the 29.52 erg/g/s central H₂ line
loss. This small ratio cannot justify dropping CIA later. In the
dense test, the continuum source is large on the saved state. Its
temperature response and photon trapping require coupled evolution.

The [line sweeps](transfer.csv) compare zero CIA, CIA via a band mean
and the actual binary spectra. In the dense test, central line heating
changes from 19.69 to 37.67 erg/g/s with spectral CIA. Using the group
mean gives 40.69 erg/g/s. Escaping line power changes from 7.715e35 to
7.707e35 erg/s. The local and global tests both matter. In the bounce
fixture the nearly zero central line source is a poor relative scale.
The largest absolute shell discrepancy between net loss and luminosity
divergence, summed and divided by the sum of absolute net line emission,
is below 2e−13 across the sweeps.

Initially the control test compared populations to the original
Run 39 checkpoints. It failed even at matched optimization, with a
2.22e−16 maximum absolute difference at step zero. Run 39 used older
hydrogen rates. To isolate this change, [control digests](baseline.csv)
compare the immediately preceding revision `fa77da76` with the restored
solver **with CIA off**. All population, luminosity, absorption and
emissivity arrays match bitwise at steps 0, 147 and 221. The comparison
retains the differences from the original saved populations separately.

## Restart and scope

The 100-shell [configuration](restart/config.toml) uses the same fitted
initial pressure profile as Run 39. Two new evolutions reached 5e6 s.
One used a new process at 2e6 s. All 50 restart checks passed including
bitwise checkpoint states, line populations, step controller, recorded
diagnostics, [energy](restart/conservation.csv), [stages](restart/h2_stages.csv)
and exported frames. The [continuous](restart/solver.csv) and
[resumed](restart/resumed.csv) records show one extra transfer after
restart because the previous process's transient cache is gone.
The [group budget](restart/radiation_budget.csv) also matched byte for
byte. Run 45 displays the restart experiment. The 375-pixel browser test
matched 1,500 H₂ values across three snapshots and two step budgets.

The second uninterrupted step took 24.38 s under concurrent load with
Julia 1.12.6 at -O0. The process peak reached 6.03 GB including compilation.
These short runs measure restart consistency. They are insufficient
to establish steady-state throughput or a memory budget for long runs.
No late fixture state has been substituted into an evolving cloud.

## Reproduce

Use the analysis checkout for the scripts. Set PRE to the immediate
pre-CIA checkout and SOLVER to the tested solver, each with the same
Manifest.toml as the original run. RUN is the original
`z19-spectral-support` directory and TABLES is the external literature
root. Use a Julia executable with `--compiled-modules=existing -O0 -t1`
for the managed commands. Run one process at a time.

```sh
set -eu
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$(mktemp -d)
here=docs/verification/h2/cia
ref=docs/verification/h2/exchange/reference/prefix.sha256
probe() { julia --startup-file=no --compiled-modules=existing -t1 -O0 --project="$SOLVER" "$@"; }
probe scripts/cia_v1.jl "$TABLES" > "$out/v1.csv"
probe scripts/cia_quadrature.jl "$TABLES" > "$out/quad.csv"
probe scripts/cia_states.jl "$RUN" "$ref" "$TABLES" "$out/states"
julia --startup-file=no --compiled-modules=existing -t1 -O0 --project="$PRE" \
  scripts/cia_baseline.jl "$RUN" "$ref" "$TABLES" > "$out/before.csv"
probe scripts/cia_baseline.jl "$RUN" "$ref" "$TABLES" > "$out/current.csv"
cmp "$out/before.csv" "$out/current.csv"
probe scripts/cia_transfer.jl "$RUN" "$ref" "$TABLES" "$out/before.csv" "$out/sweeps"
cmp "$here/transfer.csv" "$out/sweeps/transfer.csv"
(
  cd "$SOLVER"
  cloud() { bin/titan run z19 --cia --h2-tables "$TABLES" --nz 100 --rtol 0.005 \
    --compatible-gravity-work --support-msun 72.48364088190752 --every 1 --snap 1 "$@"; }
  cloud --steps 2 --out "$out/continuous"
  cloud --steps 1 --out "$out/restart"
  bin/titan resume "$out/restart" --h2-tables "$TABLES" --steps 1 --every 1 --snap 1
)
probe test/check_h2_evolution.jl "$TABLES" "$out/continuous" "$out/restart"
cmp "$out/continuous/radiation_budget.csv" "$out/restart/radiation_budget.csv"
```
