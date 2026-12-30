# Early accretion timing comparison

Run with Python 3.10 or later using the three run directories in order.

    python3 compare.py /path/to/eulerian_abn02_death_nz100 /path/to/cloud209 /path/to/only6046 > comparison.csv

The first input uses steps_eulerian.csv through at least step 514. The others
use solver.csv and diagnostics.csv through at least steps 6710 and 6707.
Run 110 is the 209-zone continuation at f441d875. The separate 209-zone
screened experiment at 9dabf9be starts from step 6046.

Use the first recorded surface mass at or above each threshold. Count steps
after the lower crossing through the upper crossing inclusive. The other
driver's M_star_Msun uses the shock or subsonic surface corresponding to
Titan's M_surface. The hydrostatic core M_star is a different diagnostic.
The histories start at different cloud states. Compare local elapsed time
during accretion only. No common initial dynamical time is assumed.

Both drivers time advance_step! including retries. Sum raw wall_s without
the other driver's budget cap. Exclude checkpoint and explorer output.
Use sum(dt_s) / sum(wall_s) for throughput. Endpoint clock differences agree
with summed durations within 0.01% across these intervals. Keeping whole
steps gives different endpoint masses. Moving the upper threshold from
0.40 to 0.38 solar masses shifts the throughput ratio from 478 to 482.

The other run's checkpoints at steps 250, 400 and 500 report dterr_rtol
0.02 and four chunks. Both 209-zone configs use 0.0003125 and one chunk.
Chunks describe configuration, and actual CPU occupancy is unknown.
The step 500 checkpoint and Run 110 share the H2 table digest, ALI,
midpoint secant iteration, and 1e-6 coupling and Newton tolerances.
These timings mix solver versions, resolution, controller settings,
parallelism and machine load. The central temperatures already differ
near 0.1 solar masses (75,000 versus 107,500 K). Test convergence in
temperature, radius, entropy and shock structure before adopting settings.

## Where the profiles differ

Use h5dump on PATH and the older independent 300-zone calculation as the
third input here. This is a different third input from the timing analysis.

    python3 -B profiles.py /path/to/eulerian_abn02_death_nz100 /path/to/cloud209 /path/to/eulerian_abn02_clean_nz300 > profiles.csv

For each 100-zone checkpoint from steps 250 through 500 at stride 25,
select the closest available surface mass in the early 209- and 300-zone
histories (strides 1 and 10). The CSV records the exact checkpoint hashes.
Check central temperature and surface mass against the histories, and
check enclosed mass differences against density times shell volume.
Average cell temperatures by mass within fractional surface mass bands,
splitting boundary cells with piecewise constant temperature. Counts
include each zone with positive overlap, so adjacent bands can share a zone.

Across 11 samples from 0.004 to 0.332 solar masses, 100-zone mass matches
are within 0.18% of Run 110. In the 10–50% band, 100-zone temperatures
are 27–34% lower with only 4–8 overlapping cells versus 13–28. Even the
outer half by mass averages 20–33% cooler. The discrepancy already spans
the protostar in the first sample. Its onset could be earlier.

The 300-zone matches differ by up to 5.6% in mass. Their 10–50% band is
3–6% cooler than Run 110 despite using the same nominal 0.02 timestep
tolerance as the 100-zone run. This is suggestive only. Step 920 of the
300-zone calculation records Picard coupling and empty H2 and CIA table
digests, while step 500 of the 100-zone run records midpoint secant and
populated digests. Both record TOV 1PN gravity and compatible_gravity_work
off. Run 110 uses Newtonian gravity with compatible_gravity_work on.
A controlled test should vary timestep tolerance on the same grid first,
then vary grid spacing with fixed physics, initial profile and solver.
