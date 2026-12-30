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
