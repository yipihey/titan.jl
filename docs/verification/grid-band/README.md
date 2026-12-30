# Local refinement from the z19 cloud

Use the science-grid-band checkout. Set LIT to the verified molecular
tables, PARENT to quarter404/cloud209 and OUT to a fresh run directory.
Use a single Julia thread and a single BLAS thread per run.

    julia --startup-file=no --project=. --compiled-modules=existing -O0 scripts/band_initial.jl "$LIT" "$PARENT" > initial.csv

This checks the original 209-zone radii, enclosed masses, velocities,
densities and temperatures against the archived step zero. It measures
initial gas profiles before the line population solve. It does not test
line population or radiation field convergence. Pressure support is
refitted separately, using the same requested match mass and halo. The
first enclosing face is at 126.7996 solar masses in each case. The fitted
fraction of gravitational weight supported by gas pressure is
0.7342311881111486 on all three grids.

Use the following two-step pilot for the 233-zone grid. The parent
comparison on this same revision uses --nz 209 without --refine-band.
For a second refinement use --nz 281 --refine-band 117 140 4.

    bin/titan run z19 --existing-cache --cloud-msun 20000 --nz 233 --core-cells 4 \
        --refine-log 35 4 --refine-band 117 140 2 --inner-rsun 0.02316917068133499 \
        --rtol 0.0003125 --compatible-gravity-work --cia --matched-ir --reconstruct-ir \
        --support-msun 72.48364088190752 --h2-iteration midpoint_secant --h2-local-start \
        --h2-opaque-core --precond-lw --correct-thermal-groups --h2-tables "$LIT" \
        --h2-spectrum racppk --compensated-density --compensated-exchange \
        --compensated-atomic-lines --out "$OUT" --every 1 --snap 1 --steps 2 --wall 1200 --until 3.15576e14

The second subdivision uses one-based shell indices on the parent grid
after --refine-log, counting the equal-width central shells. The band
covers 32.12 to 151.38 solar radii around the observed shock and cold
precursor. It ends four parent shells before the existing change in
spacing. This is a fixed grid, so the shock can leave the band. Compare
the shock radius and the neighboring mass profiles at matched physical
ages. Check both spacing transitions for numerical waves. This branch
inherits the experimental IR matching of 513e1db7 and uses the same
screening and H₂ iteration settings as the through7274 experiment.
Treat both new trajectories as experiments separate from Run 110.

## Coupled startup, revision 07e74215

Run with Python 3.11 or later and h5dump on PATH. BASE and FINE refer
to the fresh 209- and 233-zone directories. Compare only accepted states
at the same two-part clock. The comparison checks source, boundary and
configuration equality. To compare different step numbers at a common
output time, replace --through 2 by --pair BASE_STEP FINE_STEP.

    PYTHONPATH=scripts python3 -B docs/verification/grid-band/pair.py "$BASE" "$FINE" --through 2 > pair.csv

The table gives the signed fine minus parent difference at the parent
shell with largest absolute difference. Enclosed mass and velocity refer
to its outer face. Density is averaged by volume, temperature and
hydrogen molecular fraction by gas mass, IR energy density by volume.
Velocity differences are in cm/s and molecular fractions are absolute.
The other differences are relative to the parent. The comparison uses
the leading Float64 words and checks spherical shell masses against face
mass differences. It also reconstructs half-volume radius, density and
temperature in log10, velocity in km/s and molecular fraction, requiring
identical Float32 values in the Explorer binary export for every shell.
All five fields passed on the six snapshots. Comparing step 1 against
step 2 correctly failed the clock check.

Both runs advanced 2e6 then 3e6 seconds with no retries, 9 then 7 Newton
iterations and 12 then 8 GMRES iterations. At 5e6 s, the largest relative
temperature difference is 7.83e-13. The step 2 energy imbalance is
−6.21e33 erg compared with 9.49e41 erg of flux work in each run. The
absolute difference between held and escaping H₂ energy was below
6e-15 of escaping energy for both steps. This tests initialization and
short coupled evolution only.

| Zones | Process elapsed s | First advance s | Second advance s | Second advance allocated MB | Peak RSS GB |
|---|---:|---:|---:|---:|---:|
| 209 | 463.5 | 311.90 | 16.40 | 444 | 7.36 |
| 233 | 492.0 | 319.57 | 19.90 | 506 | 7.32 |

Process elapsed uses the first events.jsonl timestamp through final
status update. The first advance includes JIT compilation. A one-second
sample of the 233-zone process during the first advance showed all 84
samples inside the compiler. One subsequent step cannot establish
sustained throughput. MB and GB are decimal. Allocation measures
cumulative allocated bytes in the step, not retained memory.

Step 2 checkpoint SHA-256 digests are
`8ad1d97f14b907423fecbb87b82f3f78793516fb1f88b099b58088f00d279622`
(209) and
`c8644a9457ec011b7d2a8914c2a1c447d5eab56eb62211641d6578153ca5ba7e`
(233). The separate after7274 infrared experiment yielded its core for
tests and pilots during steps 7264 and 7265. Exclude those steps from
wall comparisons. Run 110 continued uninterrupted.

## Next common clock

Use the 209-zone initial central gas density 3.408065220557753e-21 g/cm³
and G = 6.67430e-8 cgs. The uniform sphere free-fall time
sqrt(3π/(32 G ρ)) is 35,983,529,874,076.03 s. The pilot covers just
1.39e-7 of that time. The next target is 3.75 times this initial scale,
before the old 209-zone trajectory enters rapid central contraction.
This is a comparison clock, not a physical stopping criterion. Resume
each pilot in a separate process when a core becomes available.

    bin/titan resume "$OUT" --existing-cache --every 1 --snap 1 --wall 21600 --steps 400 --until 134938237027785.12 --h2-tables "$LIT"

See the [equal-count graded control](grade.md) for the independent spacing test.
