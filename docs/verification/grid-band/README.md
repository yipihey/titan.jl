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
