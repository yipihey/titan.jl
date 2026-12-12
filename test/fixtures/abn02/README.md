# Eulerian ABN02 replay states

These are regression inputs from a local 100-zone experiment, captured 2026-12-12.
They are **not** independent validation data or a continuous reference solution.
The original experiment used multiple code revisions and restart interventions.
The labels identify snapshots, without asserting that physical transitions are resolved.
The mass and radius criteria in the old CSV differ from the legacy Explorer core.

Each file holds the original state, controller and config. Original boundary data were
outside HDF5. Replay reconstructs the logarithmic 0.03 solar radius to 22.55 pc
initial grid with the z=19 halo, checks the radii and verifies inflow values against
the saved cloud. Each replay starts a new lineage. Never reseed or repair these files.

The stored Eulerian faces differ slightly from the initial grid. For example,
the massive state has r[1] ≈ −0.744 cm with a first zone of 2.0871e9 cm.
The grid check tolerates 1e-8 of local radius (first-zone scale at the centre).
The SHA-256 check is exact. Replay leaves every stored value unchanged.
