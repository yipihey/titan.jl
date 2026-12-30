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

## Density history and time refinement

    python3 -B collapse.py "$NZ100" "$RUN108" "$NZ300" "$RUN110" > collapse.csv
    python3 -B refinement.py "$RUN111" "$RUN110" "$TIGHT" > refinement.csv

Use quarter404/cloud209 for RUN108, branch675/cloud209 for RUN110,
long746/cloud209 for RUN111 and refine750/cloud209 for TIGHT. NZ100
and NZ300 are the two external directories in the profile comparison.

The 209-zone history follows Run 108 to step 681, whose checkpoint
matches the archived Run 110 parent byte for byte. Use mass density
because logn_c in these diagnostics uses rho / m_H whereas the other
driver's nH_c includes the primordial hydrogen mass fraction. Check
each bracketing 209-zone density and temperature against HDF5 and read
the second chemistry component, the fraction of hydrogen nuclei in H2.
Other runs use their corresponding CSV fields. Interpolate linearly in
log density at the first upward crossing. Both endpoint samples are
retained. These estimates can miss features within a step and later
recrossings. Surface mass can jump when the selected face changes.

The clouds start at different densities. At 1e-17 g/cm³ the 100-zone
center is 344 K versus 129 K in Run 108. Across the sampled densities
from 1e-13 to 0.15 g/cm³, 100-zone temperatures differ from the 209-zone
values by under 1.8%. At 0.15 g/cm³ they are 71,489 and 70,470 K, but
the identified surface masses are 0.0551 and 0.00768 solar masses.
Even the bracketing mass intervals are disjoint. The density history
is nonmonotonic, so this comparison does not measure an accretion rate.
Check the radial mass distribution and surface diagnostic independently
before attributing the mass difference to stellar structure.

The older 300-zone track is a poor control for this comparison. At
1e-10 g/cm³ it gives 875 K versus about 1660 K in both other tracks.
Its step 200 checkpoint lacks the H2 population dataset present in
the 100-zone checkpoint. Agreement later at matched surface mass
does not establish spatial convergence.

The three [time refinements](../../../../../graded-transfer/options/cloud209/branch/front/passage/continuation/equal-clock/tight/README.md)
start at step 954 and end 72,462.864 s later at exactly 136594465467000 s.
With a factor 16 between extreme tolerances, all four mass-weighted
temperatures differ by less than 0.04% at the endpoint. This short
interval does not test accumulated collapse error, the 0.02 setting,
or convergence of the velocity or radiation fields.

## Contraction and infall independent of surface classification

    python3 -B contraction.py "$NZ100" "$RUN108" "$RUN110" > contraction.csv
    python3 -B contraction.py "$NZ100" "$RUN108" "$RUN110" --sensitivity > origins.csv

For each 100-zone checkpoint (anchor), keep both 209-zone checkpoints
bracketing its first central density crossing and both bracketing its
elapsed time. Age here starts at the first upward crossing of 0.01 g/cm³,
the central density used in the surface fallback. Interpolate that origin
in log density within the step and sum accepted dt thereafter. This local
clock compares accretion histories from different initial clouds. It does
not date protostar formation or compare absolute collapse times.

Radii and masses are in solar units, density in g/cm³ and temperature in K.
The peak is the most negative face velocity. The drop is the shell with
the largest outward decrease in velocity per log radius inward of that peak,
excluding the origin. Both are kinematic landmarks, neither establishes
a physical shock jump. Fixed-radius masses use constant density in each
shell, checked against differences in enclosed mass throughout the grid.

For example, anchor 375 has its recorded density at a local age of
about 12.16 million seconds versus 0.605–0.608 million seconds for the
209-zone bracket. At those densities the masses inside 10 solar radii
differ by almost fivefold. At equal elapsed time the masses inside peak
infall are 0.0508 versus 0.0521–0.0522 solar masses. The strongest
velocity drop spans 18.3–24.3 versus 11.4–12.2 solar radii.

Origins.csv gives extrema of 100/209 ratios over both bracketing states
per anchor for four choices of density origin. It includes all samples
and a later subset starting at step 300, once both calculations have
passed the earliest surface transitions. Across that subset and all
origins the mass inside peak infall agrees within 6%, yet its radius is
2.03–2.67 times larger on the coarse grid and mass inside one solar
radius is 32–36% lower. The discrepancy in compactness persists
independently of the surface finder. These samples cannot isolate
spatial diffusion, shock energetics, or differences in initial conditions.

## Instantaneous self-gravity work

    python3 -B gravity.py "$NZ100" "$RUN110" > gravity.csv
    python3 -B regroup.py "$RUN110" > regroup.csv
    python3 -B -m unittest test_gravity

Use the 11 anchors and both age brackets per anchor. Reconstruct the
fixed-grid flux from graded_face (MeshMotion.jl, f441d875 and 82ab0736)
on the saved state. For each interior face j, evaluate the Newtonian
self-gravity part of [the spatial work correction](../../../../../gravity/README.md).

    F = 4π r² u rho_face
    phi = -G m/r                  (zero at the origin)
    M = (dm_left + dm_right)/2
    force_power = -M u G m/r²
    binding_rate = F ((phi_right_node - phi_left_node)/2 + G M/r)
    gap = force_power + binding_rate

All powers are in erg/s. Sum signed terms over faces, with abs_gap the
sum of absolute face gaps. Positive gap means the force adds more power
than the discrete binding energy releases. Titan's correction adds the
gap to the energy residual, subtracting that power from the gas. Check
the transport term independently by differentiating the entire binding
sum under continuity with flux only at selected faces. The numerical
check allows roundoff of 1e-11 times summed absolute transport power.

Use radii relative to the face of maximum inward speed. Inner covers
(0, 0.5], transition (0.5, 1] and outer (1, 2]. For each state divide
the sum of gaps across all three bands by the sum of force power.
The ratio ranges from 13.5% to 24.3% on the 100-zone anchors and 1.5%
to 3.0% on Run 110 before correction. At step 375 the coarse gap is
1.74e37 erg/s, about 4540 solar luminosities, 74% inside half the
peak-infall radius. The discrepancy extends into the interior.

Regrouping tests the spatial operator without changing time integration.
Keep every second or fourth interior face, try each offset, preserve
both endpoints and retain original face mass, radius and velocity.
Volume-average the cell density and reconstruct the new flux. Keep
the original peak radius for the outer cutoff. Over 22 Run 110 states
the gap fractions are 5.6–10.6% for pairs and 16.8–33.3% for groups of
four. Widths near the cutoff can change which faces are summed.

These are instantaneous diagnostics of the uncorrected Newtonian
operator. They omit the halo, post-Newtonian terms, boundary flows and
time discretization. They do not measure a cumulative conservation error
or establish causation for the radius difference. Run 110 already
corrects gravity work. The 100-zone snapshots have TOV 1PN enabled and
compatible gravity work disabled. Titan currently restricts that correction
to Newtonian gravity. Isolate the correction with otherwise identical
Newtonian simulations before considering a change to the 1PN treatment.

## Controlled upstream replay at 100 zones

Run the following from the science branch root with Julia 1.12.6,
h5dump, the NZ100 directory and verified H2 and CIA data under LIT.
OUT must be a new path. The replay expects the specific step 375 input
identified by SHA-256. It uses no later states from that calculation.

    D="$PWD/docs/verification/perf-integration/opaque/pulse/accretion/eulerian100"
    mkdir -p "$OUT/src" "$OUT/input"
    git archive 82ab073677c743d33ebe257f56a8bd20f839e64e | tar -x -C "$OUT/src"
    cp docs/verification/abn02-manifest.toml "$OUT/src/Manifest.toml"
    patch "$OUT/src/Manifest.toml" < "$D/replay/manifest.patch"
    cp "$NZ100/ck/ck_0000375.h5" "$OUT/input/"
    export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
    export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
    julia --startup-file=no --gcthreads=1 --project="$OUT/src" --compiled-modules=existing \
        "$D/replay.jl" "$OUT/input/ck_0000375.h5" "$LIT" "$OUT/pair1"
    python3 -B "$D/replay_summary.py" "$OUT/pair1"

Both branches replace TOV 1PN with Newtonian gravity and set nchunks
to one. The ABN02 production constructor supplies the original driver's
sinh-grid boundary, including the halo. The grid must match exactly.
Each branch starts with a fresh H2 coupling workspace and the same
checkpoint state. Only compatible_gravity_work differs between paired
solves. Require TR-BDF2 to take every prescribed duration, land on the
same two-part clock and round-trip each final checkpoint exactly.
These local perturbations are separate from the continuous calculation.

| Steps over 16,384 s | Uncorrected imbalance (erg) | Corrected imbalance (erg) | Zone 37 temperature change (%) |
|---:|---:|---:|---:|
| 1 | 2.961392e41 | 8.585e33 | −1.13939 |
| 2 | 2.961384e41 | 2.268e34 | −1.13946 |
| 4 | 2.961381e41 | 3.387e34 | −1.13947 |

Imbalance is the signed sum of dE + boundary work − net sources from
the TR-BDF2 ledger, including line losses. The stored-energy normalization
alone hides this defect. The uncorrected four-step imbalance exceeds
the net flux term (3.935e40 erg) by a factor of 7.5. Dividing by elapsed
time gives 1.8075e37 erg/s, within 0.2% of the instantaneous all-interior-face
Newtonian estimate of 1.8108e37 erg/s. The remaining corrected imbalance
does not decrease with refinement. Its origin is unresolved.

Zone 37 spans 13.81–18.32 solar radii. It starts at 8527.81 K and ends
at 8590.29 K without the correction and 8492.40 K with it on four steps.
The central temperatures differ by only 0.054 K. The correction changes
local heating. Its long-term effect on the radius and the physical
accuracy of the heat distribution remain open. This comparison does
not validate TOV energy accounting.

See replay/steps.csv and replay/summary.csv for raw timings and extrema.
The first advance included compilation (275 s). Subsequent advances
averaged 5.49 s and 667 MB of cumulative allocations per step. A warm
process sample showed 14.4 GiB resident. No performance inference
between branches is warranted. During this test the separate screened
worker was suspended for 534.74 s after step 7214. Exclude its step
7215 from throughput measurements. Run 110 was uninterrupted.

## Cold precursor and the seven retries at screened step 7215

The screened experiment uses 9dabf9be417504cdbe349f0cd8d9721f3c9a767d.
Its 209-zone trajectory is separate from Run 110. S below points to
screen858/only6046. Use the unmodified manifest docs/verification/abn02-manifest.toml
in a clean archive of that revision under SRC. Use the one-thread environment
above and a fresh output directory TRIAL.

    PYTHONPATH=scripts python3 -B "$D/cold.py" "$S" 7160 7218 > mechanical.csv
    python3 -B "$D/retries.py" "$S" retries > retries.csv
    python3 -B "$D/retries.py" "$S" pulse > pulse.csv
    julia --startup-file=no --gcthreads=1 --project="$SRC" --compiled-modules=existing \
        "$D/precursor.jl" "$S" "$LIT" "$TRIAL"
    h5diff "$S/ck/ck_000007215.h5" "$TRIAL/n1-true.h5" /state /state

[Mechanical powers](precursor/mechanical.csv) are endpoint values in
erg/g/s with positive sign heating gas. Reconstruct only the spatial
self-gravity correction, kinetic advection residual and artificial
viscosity from the fixed spherical mesh, with cq1=0, cq2=1, cqvis=4/3
and av_zone=2. The H2 line term and convective flux convergence use
archived Float32 frames. This is a partial budget. The halo, temporal
corrections, gas internal energy advection, pressure work, continuum
exchange and other sources are outside these columns. Flow time is
shell mass over absolute mean face mass flux.

At shell 133 the gas falls below the 54.5 K boundary bath between
7172 and 7173. The bath specifies incoming radiation and does not set
a gas temperature floor. At 7214 the gas is at 5.432 K and Mach 236.
The gravity term contributes −90,802 erg/g/s versus +9,068 from kinetic
advection and +35 from H2 lines. Artificial viscosity is inactive here.

[Retry estimates](precursor/retries.csv) reproduce all eight recorded
maxima from the original stages. The first temperature failure at 5349 s
is followed by IR energy failures. Even before weighting, the normalized
curvature increases from 3.88 at 2888 s to 70.27 at 126 s, across different
controlling shells. Shell 131 has a radial light-crossing time of 12.29 s.
The [face luminosities](precursor/pulse.csv) show the IR flux entering
131 rising from 373.91 to 400.31 solar luminosities in the accepted
2.522 s step. The outgoing flux reaches 376.98. These values use
4πr²F at each saved face, excluding advection and pressure work.
The source of this fast IR redistribution is still unresolved.

### Matched short-step sensitivity

[Four trajectories](precursor/steps.csv) start with the same checkpoint,
boundary, controller and angular history. Only the gravity work flag and
step cap vary. The baseline with the recorded duration reproduces the
entire saved /state group exactly. The controller rejection count differs
because the seven failed proposals were skipped. All four endpoint files
passed exact reload checks. The separate screened worker paused for 640 s
after step 7218. Exclude 7219 as well as 7215 from timing comparisons.

| Steps | ΔT₁₃₃ with correction (K) | ΔT₁₃₃ without (K) | Signed imbalance with / without (erg) |
|---|---:|---:|---:|
| 1 | −0.000301200 | +0.003924362 | 3.33e34 / 1.04e37 |
| 2 | −0.000301200 | +0.003924362 | 7.61e34 / 1.04e37 |

Disabling the correction reverses the local temperature trend but
degrades energy conservation. This isolates the immediate sensitivity,
not the origin of the entire cooling history. For both partitions, changing
the flag shifts final shell 131 IR energy density by less than 2e−10
erg/cm³. Halving the step changes it by about 7.75e−5 erg/cm³, 0.046%
of the final value. Neither ignoring the IR error nor imposing a thermal
floor is justified by these experiments.

### Offline numerical alternative

    PYTHONPATH=scripts python3 -B "$D/work_split.py" "$S" > split.csv
    PYTHONPATH=scripts python3 -B -m unittest discover -s "$D" -p 'test_*.py'

In the [offline calculation](precursor/split.csv), let D be the signed
spatial work gap at an interior face, M its nodal mass, u its velocity,
and c² the adjacent mass-weighted mean squared sound speed inferred from
the saved zone Mach numbers. Minimize da² + (dq/c)² subject to
M(u da + dq) = −D. Here da is an acceleration change and dq a specific
heating change. This choice measures both changes in acceleration units
using the acoustic speed. It is a numerical hypothesis, not an entropy
proof. It gives da = −u D / (M (u²+c²)) and dq = −c² D / (M (u²+c²)).
For a stationary face D vanishes, and no division by u is needed.

At step 7214 the implied heat in shell 133 is the half sum of the two
adjacent dq values, about −22 erg/g/s. The acceleration change at face
133 would be 2.86% of local self-gravity and at face 130 about 8.94%.
Those changes warrant momentum, equilibrium and spatial refinement checks
before considering production use. The offline calculation modifies no
solver, input, or saved state.

### Coupled experiment with the split enabled

Commit 4efa5837 on science-work-split implements the alternative behind
an opt-in flag. Use the split branch's docs/verification/gravity/split.md
to generate SPLIT, keeping the original TRIAL controls from the previous
section. From this science-perf-integration checkout run

    python3 -B "$D/split_summary.py" "$TRIAL" "$SPLIT"

The [paired comparison](precursor/split_summary.csv) checks the two-part
clock of each step. It gives the largest absolute profile differences
with their signs and one-based indices. Temperature and density are
relative to the listed control, face velocity differences are in cm/s,
energy imbalances are signed sums in erg, and E131 is in erg/cm³.
The [split runs](precursor/split_steps.csv) used 2.522250354 seconds in
total. Shell 133 warmed by 0.003923354 K in both partitions. With two
half steps the imbalance was 7.64e34 erg versus 7.61e34 for the thermal
correction and 1.04e37 without correction. The largest velocity change
relative to thermal-only was +0.733 cm/s at face 129. The split changed
shell 131 IR energy by less than 1.3e−10 erg/cm³ relative to thermal-only.
The pulse persists. This short test establishes neither a long-term
temperature recovery nor a timestep improvement.

The isolated branch passed 28 potential derivative and 313 gravity work
assertions. The pressure-balance benchmark at 24, 48 and 96 cells gave
mass-weighted RMS velocities of 189.982, 48.575 and 12.210 cm/s at 100 s.
A discrete stationary star remained within 7.20e−10 cm/s of rest after
20 steps with and without the split. Both versions passed the 100-zone
Noh test but the median downstream temperature was 12.96% high for both,
inside the existing 14% test limit. The temperature error warrants a
separate resolution study. The tests do not establish shock accuracy
in the accretion regime. Exclude screened steps 7221 and 7222 from
timings because that worker yielded its core during testing.

## Cost before the Run 110 fork

    python3 -B collapse_cost.py "$NZ100" "$RUN108" > collapse_cost.csv

Use the same inputs as collapse.csv. Count whole accepted steps between the
first central density crossings, excluding the starting sample. Density is
in g/cm³. These intervals precede the Run 108 checkpoint inherited by Run 110.
See also the [independent gravity-work trial](interval/README.md).

From 1e-15 to 1e-11, mean steps in physical seconds are comparable. The two
first samples overshoot the lower density by different amounts and elapsed
years differ by 36%. From 1e-8 to 1e-3, elapsed years agree within 1.3%.
Here nz100 takes 5.62 times larger mean steps at 10.94 times lower mean
wall cost, giving 61.5 times the throughput. The 209-zone solver rejects
zero attempts in all three windows. Check accuracy of accepted steps and
cost per iteration before changing retry logic. The logs do not isolate
the effects of resolution, solver version, CPU use or error tolerances.

## Outward IR pulse following the accepted step 7214

Use the screened root S and short replay TRIAL from the cold precursor
section. The second command uses the thermal gravity-work controls.

    python3 -B "$D/angular.py" "$S" > angular.csv
    python3 -B "$D/angular.py" "$S" "$TRIAL" > angular_split.csv

For each [accepted error maximum](precursor/angular.csv) at steps
7215–7243, reconstruct the IR energy in the controlling shell from
the checkpoint's four angular history columns. Integrate each half
annulus using the volume inside the outer sphere minus that inside
the inner sphere. Add the bath to each direction. Energy densities,
their changes and individual contributions use erg/cm³. Side 1 means
outward and 0 inward. Ring numbers start at one. Each ring turns
in the corresponding shell. L130 is 4πr²F at shell 130's outer
face in solar luminosities. T is in K. Steps and crossing times
are in seconds. Changes refer to the same shell on consecutive steps.

All 29 accepted maxima were group 1 radiation energy. The reconstructed
energies agree to 1e−12 relative in these samples. The absolute net
inward contribution never exceeds 0.145% of the absolute energy density
change. The largest single directional contribution was outward in
ring 129 in 24 samples, 127 in three and 126 in two. No single ring
accounts for the entire pulse. The largest absolute H₂ fraction change
in a controlling shell was 4.98e−8 or less. This does not exclude
indirect chemical effects in other shells.

The [matched endpoint comparison](precursor/angular_split.csv) localizes
the initial redistribution. In 2.52225 s shell 130 loses 2.752e35 erg
of IR energy while shells 131 and 132 gain 2.675e35 and 9.117e33 erg.
The IR luminosity leaving shell 129 rises by just 0.337 solar luminosities
while that leaving 130 rises by 26.40. Two half steps yield a rise of
25.91 and a 4.36% smaller gain in 131. These are endpoint fluxes and
changes in storage, not a time-integrated source budget. The half steps
start from the same angular field after a 5182 s step. Neither replay
tests convergence of that starting field. Refine the preceding step
before attributing the pulse to physical emission or changing error
weights. Exclude step 7224 from performance measurements because the
screened worker yielded its core during the long split-work experiment.

## Nonmonotonic IR error before the pulse

The [pre-pulse replay](onset.jl) starts from screened step 7213 with
unchanged physics, controller history and tolerances. Using the same
Julia checkout, environment and input paths as precursor.jl, set OUT
and OTHER to new directories.

    julia --startup-file=no --gcthreads=1 --project="$SRC" --compiled-modules=existing "$D/onset.jl" "$S" "$LIT" "$OUT" 1 2
    h5diff -q "$S/ck/ck_000007214.h5" "$OUT/n1-1.h5" /state /state
    h5diff -q "$S/ck/ck_000007215.h5" "$OUT/n1-2.h5" /state /state
    julia --startup-file=no --gcthreads=1 --project="$SRC" --compiled-modules=existing "$D/onset.jl" "$S" "$LIT" "$OTHER" 2 4

The original 5182.149 s step and following 2.52225 s probe both
reproduced /state exactly, including angular histories. The probe was
capped at the accepted duration, skipping its original retries.
[Recorded checks](precursor/onset/errors.csv) use n subdivisions,
substep i and check j. At identical starting state, the full step had
peak normalized curvature 0.604 against a limit of 1.2. Halving the
proposal raised it to 1.983. Six rejected accuracy checks all came from
IR energy, first in 133 and then 131. The error reached 22.10 at
37.64 s before falling to 0.658 at 2.546 s. The [initial partition
attempts](precursor/onset/partitions.txt) without detailed logging also
gave 2.546 s with the half cap and 2.527 s with the quarter cap.

Neither partition reached a common endpoint. This demonstrates a
nonmonotonic error estimate over trial duration at fixed state. It
cannot establish that the large step resolved the transient or that
the short-step pulse is physical. Check the angular sweep response
to timestep with stationary material and identical initial radiation
before considering changes to the controller. Exclude screened step
7245 from wall comparisons because its worker yielded to these replays.

The [fixed-gas diagnostic](frozen/README.md) isolates the repeated IR pulse at a partially matched face and tests an offline alternative.

The [coupled replay](matched/README.md) tests full downstream matching on the 209-zone grid and probes the recovered state after timestep refinement.

## Timing at comparable accretion ages

    python3 -B age_cost.py "$NZ100" "$RUN108" "$RUN110" > age_cost.csv

Use the local age from contraction.py, measured from the first upward
crossing of central density 0.01 g/cm³. The initial clouds differ, so this
clock tests early accretion only. For each age boundary use the first
accepted endpoint at or above it. Count whole steps following the lower
endpoint through the upper endpoint. Divide total simulated duration by
total solver time to account for overshoot. The 100-zone history reaches
6.236 years at the upper crossing versus 6.002 years for 209 zones.

From 0.1 to 6 years the 100-zone calculation advances 443 times as much
physical time per wall second. Mean accepted steps are 24.5 times longer
and cost 18.1 times less. The throughput ratio rises from 358 over the
first interval to 512 over the second. The 100-zone solver takes more
Newton iterations per accepted step in both intervals. Reducing Newton
iteration counts alone would leave most of the gap unexplained. This
comparison is sensitive to resolution, physics and numerical controls
as discussed above. The endpoint central temperatures differ by 32%.

## Shell energy budget before the accretion shock

Use the full IR matching experiment at commit 513e1db7 and its
through7274 archive (steps 7200–7255, see matched/recurrence). Set D to
this documentation directory, LIT to the input table directory and OUT
to a new directory. Run the first command from the experiment checkout.

    OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 julia -t1 --project=. "$D/shell_budget.jl" "$ARCHIVE" "$LIT" "$OUT" 7200 7255
    python3 -B "$D/shell_summary.py" "$OUT" "$ARCHIVE" 7200 7255 > "$OUT/shell.csv"
    PYTHONPATH=scripts python3 -B "$D/cold.py" "$ARCHIVE" 7200 7255 > "$OUT/mechanical.csv"

The 56 snapshots cover 63,540.107 s. For each fixed shell 131–135,
evaluate the gas and mass residuals at unchanged state, without a coupled
line field. The specific power is (e R_mass − R_gas)/dm plus the signed
H₂ heating read once from the Float32 frame (−h2_line_net/ρ).
This tests the gas equation and uses the archived line source. It cannot
independently verify the transfer calculation or the spectral content of IR.
Each group includes its own Λ_line subtraction. The gas row must be
separate from the radiation rows. Gravity includes the configured halo.
Compare the reconstructed terms with this power at each endpoint. The
maximum absolute gap divided by the sum of absolute powers was 5.6e-13
or less. Against cold.py's independent mechanical reconstruction without
halo, the largest difference for gravity, kinetic or viscous power divided
by max(1 erg/g/s, absolute power) was below 3e-9.

In shell.csv, T0 and T1 are kelvin. All columns from de onward are erg/g.
Positive contributions increase specific internal energy. The temperature
increment averages the two EOS evaluations changing T first and last.
Other inputs vary together, including density, composition, radiation and
columns. order_spread sums absolute differences between the two orderings.
The integrated powers use endpoint trapezoids. The remainder includes
quadrature and finite-step terms absent at unchanged state, including
kinetic and binding corrections. It is not a global conservation error.

Shell 133 falls from 14.989 to 4.9685 K. Of the 5.610e8 erg/g lost,
5.436e8 is associated with temperature. Changing the order of EOS inputs
shifts the split by at most 260 erg/g in aggregate. Gravity-work adjustment
removes 5.767e9 erg/g. Advection restores 4.551e9 and the kinetic term
restores 5.806e8. Both IR and H₂ heat at all 56 endpoints, contributing
5.158e7 and 2.858e6 respectively. The remainder is 0.052% of the loss.
The strong cancellation makes this shell sensitive to discretization of
gravitational work even with accurate global energy conservation. The
result is specific to the fixed mesh and trajectory tested here.

The separate after7274 continuation yielded its core for this audit for
117 seconds during step 7260. Exclude that step from wall comparisons.
Run 110 continued uninterrupted.

## Spatial sensitivity of the gravity correction

    python3 -B "$D/face_refinement.py" "$ARCHIVE" 7200 7255 > face_refinement.csv
    python3 -B "$D/face_refinement.py" "$RUN110" 7115
    python3 -B "$D/face_refinement.py" "$S" 7109 7110

Use through7274 as ARCHIVE and the original screened only6046 as S.
This is a local truncation study of the self-gravity operator at a single
face at a time. It does not evolve a finer mesh. Indexing starts at one.
With M the average adjacent cell mass, g the magnitude of gravitational
acceleration, A the face area and J the discrete jump in binding energy
per unit mass, gravitational transport balances kinetic work when the
mass flux uses density ρ* = M g / (A J). This is a diagnostic reference,
not a proposed flux. In particular ρ* need not be a consistent upwind
reconstruction near shocks.

Preserve the face radius, velocity and enclosed mass. For inflow, fit
the three shell averages used by graded_face with two independent local
profiles. The power fit is a monotone constant plus a power of radius,
using the geometric progression of successive density differences on a
log grid. The quadratic is in volume coordinate and can turn around in
the farthest shell. Treat it as a sensitivity check. Both integrate
analytically over the original and subdivided shells. Each native result
must reproduce the independent binding derivative in gravity.py.
Refinement divides the local log spacing by the tabulated factor.
Different faces use different fits and cannot be assembled into a
single refined solution.

The two dimensionless columns split ρ_flux/ρ* − 1 at the fitted face
density. Reconstruction is (ρ_flux − ρ_fit)/ρ*. Geometry is ρ_fit/ρ* − 1
and includes the mass averaging and potential quadrature. Multiply their
sum by −u g to obtain the signed specific heating rate in erg/g/s at
the face. Each neighboring cell receives half this rate.

At step 7255, face 133 contributes −187,937 erg/g/s before partition.
At half spacing the power fit gives −48,269 and the quadratic −29,191.
At quarter spacing these fall to −12,152 and −5,985. The power fit
attributes 42% of the native deficit to reconstruction and the quadratic
82%. Both imply substantial sensitivity to spatial resolution. Neither
identifies a unique subcell density. Check the whole coupled shock on a
finer grid before drawing conclusions about the temperature trajectory.

The effect predates the IR experiment. At Run 110 step 7115 the same
face gives −185,219 erg/g/s. The screened steps bracketing its clock
give −185,203 and −185,208. Shell 133 is still 61.16 K in Run 110
at that step (cold.py), well before the experimental 4.97 K endpoint.

## Upstream spacing change at 196 solar radii

Use Run 110 as RUN110 and only6046 as S. These checks read saved
checkpoints. The smooth-flow calculation runs entirely offline.

    export PYTHONPATH="$PWD/scripts"
    python3 -B "$D/spacing.py" "$RUN110" 6046 6603 6881 7114 7126 > transition.csv
    python3 -B "$D/spacing.py" "$S" 6602 6603 6879 6880 7108 7109 7120 7121 > screened_transition.csv
    python3 -B "$D/spacing.py" > spacing.csv
    python3 -B "$D/spacing.py" --bands > band_jumps.csv
    python3 -B "$D/mass_path.py" "$RUN110" "$S" > mass_path.csv
    python3 -B -m unittest discover -s "$D" -p 'test_*.py'

Face 145 is the inner edge of shell 145. The log spacing increases by
four there. The [measured deficit](transition.csv) is the signed sum
of gravitational force power and binding-energy derivative divided by
force power for transport through that face. Positive values require
internal energy removal under the current compatible-work rule.
Gravity, kinetic and viscosity are specific heating rates in erg/g/s for
the shell exterior to that face, including both of its faces. Transit
time is shell mass divided by absolute mean face mass flux. These terms
use gas self-gravity and omit the external halo. Temperatures are kelvin.

At Run 110 step 7114, face 145 is infalling at 99.01% of the local
point-mass free-fall speed. The deficit is 23.908% there versus 0.683%
at 144 and 4.563% at 146. The screened checkpoints 7108 and 7109
bracketing this time both give about 23.91%. The large deficit already
exists at step 6046 when shell 145 is still at 1597 K.

### Smooth pressureless reference

Set GM₀ = 1 and the transition radius R = 1. Use inward speed sqrt(2/r)
and density proportional to r^(-3/2), giving constant mass flow. Use exact
shell means and enclosed gas masses with ρ(R)R³/M₀ = 1e−12, also checking
1e−14 against the analytic tracer limit. This isolates spatial work in a
smooth prescribed field. There is no temperature or shock in this test.

For adjacent faces l < r < h, the ratio of binding transport to the
magnitude of force work at r, using the exact density at r, is

    C = (3/2) (r/l − r/h) / [(h/r)^(3/2) − (l/r)^(3/2)].

This follows by dividing area times face density times the centred
potential difference by the nodal mass times acceleration. Column
geometry is 1 − C. Reconstruction adds C times one minus the ratio
of reconstructed to exact face density. With log widths a and b on the
inside and outside, 1 − C = 5(b − a)/4 plus second-order terms. A fixed
width ratio across refinement therefore leaves a first-order face error.

[Results](spacing.csv) cover a common log span of 20 inner widths
(0.06459370915909526 each). The native jump produces 23.22% deficit,
21.94 percentage points from geometry alone. The maximum is taken over
the inner faces of the sampled shells. Gravity and kinetic are signed
specific energy increments normalized by GM₀/R. They use the exact
flow transit time of each shell with frozen spatial terms, including
both boundary contributions. They are not a coupled gas budget.

At equal count (eight shells), delaying the jump by four fine widths
gives 23.22% peak deficit and −0.04784 combined increment. Increasing
the log widths linearly instead gives 7.20% and −0.03320. On repeated
refinement peak deficit approaches first order at the jump and second
order on the ramp. Integrated increments approach second order in both
cases. A short ramp still leaves appreciable cooling.

The [nested pilot grids](band_jumps.csv) all retain face 145. In smooth
infall the 233-zone band also introduces −3.99% and +4.16% deficits
at parent faces 117 and 141. These are reference-flow estimates only.
The nested test can probe sensitivity near the shock, but cannot settle
the upstream error. Compare a mesh with continuous grading over the full
infall region before relying on cold gas temperatures.

### Inward mass paths

[Mass paths](mass_path.csv) sample the same enclosed gas mass as it
passes successive shell mass midpoints. Use the midpoint of shell 133
at Run 110 step 7114 for the first comparison, then the midpoint at
screened step 7274 for the later path. Explorer frames locate candidate
crossings. Float64 checkpoints must bracket each one. Interpolate
linearly in the midpoint enclosed mass between the two listed steps.
Seconds start at the midpoint of shell 148 on each path. Columns T_left
and T_right are the two bracketing temperatures. These are Eulerian
samples at fixed mass, subject to mixing, advection error and temporal
resolution. They do not represent a separately evolved parcel.

| Mass (solar) and history | T146 | T145 | T144 | T133 |
|---|---:|---:|---:|---:|
| 0.443433 Run 110 | 1732 | 845 | 201 | 61.14 |
| 0.443433 screened | 1732 | 846 | 202 | 61.34 |
| 0.447501 screened | 1730 | 804 | 134 | 4.94 |

The later path takes 1.945e6 seconds from 144 to 133. Most of its
temperature drop precedes the near-shock shell. The association with
spacing and the smooth-flow deficit motivate a controlled change of
mesh. Neither measures how much of the drop is caused by gravity work
once advection, pressure, radiation and chemistry respond.

## Explorer gravity-work comparison

Open the Run 110 viewer with the query
`?run=run110&view=gravity-deficit&step=7114&zone=144`.
The Explorer labels faces by the shell on their inside. Zone 144 thus
selects face 145, the inner edge of shell 145. Both plotted quantities
are percentages. Positive deficit means binding transport provides
less power than the gravitational force supplies to infall. With the
full thermal correction the difference is taken out of the gas.

The estimate reconstructs nodal speeds from the Float32 mean velocities,
using a stationary origin. It skips uncertain or non-inward speeds and
faces outside the available halo core. The reference curve applies the
same graded density reconstruction to exact shell averages of smooth
point-mass infall on the displayed grid. Its density normalization cancels.
It excludes the first face and the exterior boundary stencils. Neither
curve uses the accepted-step energy ledger. Estimates assume the graded
transport scheme and may differ from historical solvers using other fluxes.

Earlier Explorer versions used a midpoint slope in the work plots and a
different reconstruction in the mass transport plots. At step 7114,
converting the old estimate for shell 145 to erg/g/s gives −132,748,
about 8.63% too large in magnitude. The shared reconstruction now gives
−122,198, consistent with [the checkpoint](transition.csv). This
display correction leaves simulation data and solver behavior unchanged.

Use a Run 110 URL ending in a slash and the same D as above. The browser
test requires Playwright with Chromium. It downloads the profile CSV
through the page at a 375 × 812 mobile viewport.

    node test/explorer_gravity_math.cjs
    node test/explorer_gravity.cjs "$URL" "$D/transition.csv"

The math checks include both donor directions, flow reversal, velocity
uncertainty, halo support, centre agreement, the exposed flux on the
adjacent shell, and analytic free-fall profiles. The browser test
requires agreement within 0.001 percentage points for the face deficit
and 0.1% for the two nonzero shell power estimates. These are display
precision checks for this fixture, not solver tolerances. The maximum
observed discrepancy over faces 142–147 was 0.000070 percentage points.
The analytical grid reference at face 145 is 23.22042% compared with
23.22040% from the rounded Explorer radii. The separate after7274 IR
experiment yielded its core during step 7273 for browser checks. Omit
that step from wall comparisons.

## Energy carried through the grid transition

Use the screened 9dabf9be checkout with its only6046 archive, and a fresh
output directory. Set D to this documentation directory.

    OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 julia -t1 --project=. "$D/shell_budget.jl" "$ARCHIVE" "$LIT" "$OUT" 7000 7274 131 148
    python3 -B "$D/control_volume.py" "$OUT" "$ARCHIVE" 7000 7274 > "$OUT/control_volume.csv"
    python3 -B "$D/control_volume.py" "$OUT" "$ARCHIVE" 7000 7114 | tail -n +2 >> "$OUT/control_volume.csv"
    python3 -B "$D/control_volume.py" "$OUT" "$ARCHIVE" 7114 7274 | tail -n +2 >> "$OUT/control_volume.csv"

[Fixed shell budgets](control_volume.csv) use inward mass rates at both
boundaries. The exit and entry energies are separate mass-flux weighted
means. Their difference measures the contrast across the band over a
time window. Material can accumulate or drain, so these means need not
sample identical parcels. See the enclosed mass paths above.

For the balance subtract the starting specific internal energy of the
innermost selected shell from all cell and face energies. This reduces
cancellation from binding energy. Divide the change in stored energy,
integrated net incoming energy and integrated source terms by incoming
mass (erg/g). The mass gap is the storage change minus net inflow divided
by incoming mass. Check shared face values and the product rule for
advected energy at every endpoint. The boundary term already includes
advection. Use trapezoidal integration over actual accepted durations.
The remainder includes quadrature and finite-step effects. It is not
a discrete conservation test of the time integrator.

Over steps 7000–7274, exit minus entry is −1.735e11 erg/g across shells
144–145, versus −8.59e9 across 146–148 and −6.24e9 across shell 133.
Across 144–145 the gravity-work correction contributes −2.194e11 erg/g,
kinetic terms +3.082e10, compression +1.210e10, and H₂ and IR together
+6.49e8. Stored energy changes by −2.33e9 erg/g. The absolute remainder
is 1.79e5 erg/g and the absolute mass gap is 2.29e−8. Sampling every
other endpoint changes the exit contrast by 0.00066%. Splitting at
7114 gives −1.717e11 and −1.776e11 erg/g. The transition is a persistent
source of low internal energy in this replay. A matched grid study is
still needed to isolate geometry from the coupled flow response.

The separate after7274 experiment yielded its core during step 7274
for this reconstruction. Exclude that step from wall timing as well.

## HD heating in the cold shell

Use 513e1db7 with its after7274 archive. Run the second command from
the integration checkout. OUT must be a fresh path.

    OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 julia -t1 --project=. "$D/shell_budget.jl" "$ARCHIVE" "$LIT" "$OUT" 7255 7274 133 133
    PYTHONPATH=scripts python3 -B "$D/ir_balance.py" "$OUT" "$ARCHIVE" 133 7255 7274 > "$OUT/ir_balance.csv"

[Shell 133](ir_balance.csv) has T in K, IR energy density E in erg/cm³,
energy mean opacity in cm²/g and powers in erg/g/s. Positive line power
heats the gas. Continuum absorption minus emissivity plus line power
gives the IR term. The explicit H₂ source is separate. The line column
includes HD and atomic bound-bound exchange. The HD estimate uses
Float32 Explorer abundances except for checkpoint xH2, because the
neutral fraction is a small residual. At primordial D/H the smooth
ratio correction in _doh_from_yp_yd rounds to unity. In this cold MG6
case the first band extends to 0.7551 eV and contains the full thermal
Planck energy to machine precision.

Between 4.9685 and 3.6262 K the continuum absorption falls from 1.919
to 0.431 erg/g/s. The line term rises from 2598 to 9161 while E changes
by only 0.054%. Reconstructing HD alone matches the entire line term
within 0.6 parts per million across 20 endpoints. The net specific
internal energy derivative rises from −5910 to −374 erg/g/s. The HD
response slows cooling in a shell already cold from mechanical losses.

Both hd_lte and hd_low evaluate at 10 K for all these states. At fixed
composition and density this freezes HD emissivity j while the inferred
absorption scales as j E/(a T⁴). This extrapolation is a property of the
implementation. It cannot establish a physical low-temperature equilibrium.
No rate or temperature floor was changed. Exclude step 7275 from timing
because the IR worker yielded its core twice for these diagnostics.

## Frozen inflow on the graded grid

Use the screened only6046 archive at 9dabf9be and the step-zero
209-zone graded pilot at 4f5d6d60. Run from the integration checkout.

    PYTHONPATH=scripts python3 -B "$D/frozen_ramp.py" "$ARCHIVE" "$PILOT" 6047 7000 7114 7274 > "$OUT/frozen_ramp.csv"

[Results](frozen_ramp.csv) compare the same instantaneous inflow profile
on grids with 209 zones. Grade N varies the log width over 2N shells
centred on parent face 145. The N=4 radii come directly from the pilot
and must match the analytic construction. Other N use that construction.
Interpolate log inward speed in log radius. Integrate a power law inside
each parent shell, normalized to its mass, preserving enclosed mass at
unchanged faces. The infall model uses slope −1.5 and the local model
estimates it from adjacent shell averages at log midpoints.

Use the same shells 134–155 for every width to include the adjacent
stencils. The peak is over their inner faces. Sum instantaneous
self-gravity adjustment, kinetic and viscosity powers over the shells
and divide by the common incoming mass rate at face 156 (erg/g).
These are spatial operator comparisons. The flow varies with radius,
so this normalization does not give the energy lost by a parcel.
Pressure, transport of internal energy and microphysics are excluded.

At 7274 the native peak is 23.93%. N=4 reduces this to 6.95% and N=8
to 5.27% with the infall model. The summed mechanical contribution
changes from −5.063e11 to −3.877e11 and −3.226e11 erg/g, respectively.
This reduces the magnitude by 23.4% and 36.3%. Restricting the N=4
comparison to shells 138–150 gives 26.2% because less unchanged flow
is included. At 6047 the wider interval already gives similar reductions
(23.4% and 36.2%). Both projections agree within 0.2% on the summed
contribution for the tested widths and snapshots. The wider ramp moves
faces closer to the shock and could change its resolution. Test the
coupled response before changing production settings.

## Comparing the collapse clocks

    python3 -B grid_clock.py "$RUN108" "$NATIVE209" "$GRADED209" > clocks.csv

The [baseline](grid_clock.csv) contains Run 108 alone. Use complete
accepted histories from step zero with every checkpoint retained. Run
indices follow argument order starting at zero. The reference must span
all measured thresholds. Later runs contribute only crossings already
reached. A missing crossing does not indicate a zero delay.

Use the first upward central density crossing of each decade in g/cm³.
Check both endpoints against the Float64 checkpoints. Interpolate time,
temperature and xH2 (fraction of H nuclei in H₂) linearly in log density.
Use the initial central gas free-fall time sqrt(3π/(32 G ρ_c0)) of the
reference throughout, 35983529874075.22 s for Run 108. The graded pilot
differs by 54 s on this scale. Subtract clocks before normalizing, keeping
the low words. Positive delay means later collapse. The two bracket
widths are full accepted steps in the same units. Interpolation alone
cannot establish differences smaller than these steps. Wall seconds sum
raw solver times through the upper endpoint including compilation and
any pauses. They describe recorded cost, not isolated solver speed.

The native and grade_log=4 pilots use df80c158 and 4f5d6d60 respectively.
Their first scheduled stop is 134938237027785.12 s (3.75 reference times).
Run 108 first passed this at step 205. Its central density reached
0.01 g/cm³ at step 629 (3.796027398 reference times). After a clean
first stop, continue each from its own checkout using the same tables,
one Julia and one BLAS thread. Set S to the accepted first stop step.

    bin/titan resume "$RUN" --existing-cache --every 1 --snap 1 --steps "$((750-S))" --wall 64800 --until 136737413521488.9 --h2-tables "$LIT"

These limits give a bounded comparison through collapse if the trajectories
remain similar. They do not cover the later cold precursor near 0.44 solar
masses. Inspect density, shock development and the energy history before
extending through accretion. Keep these grid tests separate from Run 110.

## Mechanical loss relative to compression

    PYTHONPATH=scripts python3 -B "$D/drain.py" "$RUN110" 750 2000 3000 4000 5000 6000 7114 > drain.csv

The [reference profiles](drain.csv) use checkpoint masses, densities and
velocities for the self-gravity and kinetic powers. Infer the pressure
from the saved Mach number and the mean of both face velocities using
the coupled solver's cₛ² = 5P/(3ρ). This sound speed is the one used by
the residual. Do not replace its coefficient with the convection model's
Γ₁. Divide the negative sum of the two specific powers by −P div(u)/ρ,
only for positive compression. Powers are in erg/g/s. Exclude viscosity
(listed separately), advection of internal energy, radiation and changes
within the timestep. This ratio is sensitive to weak compression.

At shell 145 the sampled ratio rises from 0.197 at step 750 to 0.658
at 3000 and 1.788 at 4000. A value above one means that even compression
cannot offset the combined gravity adjustment and kinetic transport.
Other energy terms can still reverse the net temperature trend. The
step 750 pilot can expose an early difference between grids. It cannot
establish the late accretion outcome.

For an independent check, evaluate drain.py on the screened archive at
7000, 7114 and 7274. Compare with −(gravity + kin)/pressure in rates.csv
from the fixed shell budget. Maximum relative difference over shells
142–147 was 6.46e−8 or less. The Explorer uses rounded profiles, inferred
face velocities and the known halo core. The mobile browser test above
also checks this ratio and its mechanical-drain link in Run 110. The
largest relative discrepancy against the six step 7114 samples was
0.0038% or less. The 233-zone pilot temporarily yielded its core during
step 3 for browser testing. Exclude that startup step from timings.

### Timing of the mechanical loss

    PYTHONPATH=scripts python3 -B "$D/drain_crossings.py" "$RUN110" 681 7150 > drain_crossings.csv

Scan the archived Float32 fields and reconstruct face speeds recursively
from zero central speed and the stored shell means. Check ratios within
0.1% of unity and apparent changes of side with the checkpoint data.
This screening margin exceeds the observed display error in the step
7114 comparison. It is not a bound on every frame. For each reported
crossing confirm both endpoints with the higher precision mechanical
reconstruction, retaining the archived Mach number for compression.

The [two crossings](drain_crossings.csv) fall between steps 3328 and
3329 at shell 145 and between 4863 and 4864 at shell 144. The right
endpoints have surface masses of 0.08109 and 0.19829 solar masses.
The temperatures are still 1987 and 1832 K. No return crossing was
detected through step 7150. Times are seconds from the start of the
cloud, with dt giving the full width of the bracket. This ratio flags
the mechanical terms only. The balance can change well before the
gas becomes cold.

### Extending the fine grid outwards

    PYTHONPATH=scripts python3 -B "$D/outward.py" "$ARCHIVE" 6047 7000 7114 7274 > outward.csv

Use only6046 and the same two frozen density projections as above.
Keep every face through parent face 145 (196 solar radii). Each added
block replaces one coarse shell with four fine shells, adding three
zones. For B blocks, the corresponding z19 options on 4f5d6d60 are
nz = 209 + 3B, refine_log = (35 + B, 4), grade_log = 4B. To isolate the
effect of grading also evaluate grade_log = 0 at the same resolution.
Grading spans 8B new shells over exactly 5B old coarse widths. The
outer grid beyond this span is unchanged. No checkpoint was restarted
on a different grid.

[Spatial comparisons](outward.csv) use the physical interval of native
shells 138–163, extended far enough to cover even the longest ramp and
its exterior stencils. Normalize by the same inward mass flux at the
outer edge. This differs from the shorter interval in frozen_ramp.csv.
At step 7274, for the infall projection, the magnitude of the combined
gravity correction, kinetic and viscous powers per incoming gram is

| Zones | Sharp (erg/g) | Graded (erg/g) | Graded reduction vs native |
|---|---:|---:|---:|
| 209 | 8.973e11 | — | — |
| 212 | 7.212e11 | 5.521e11 | 38.5% |
| 215 | 5.635e11 | 3.730e11 | 58.4% |
| 218 | 4.473e11 | 2.789e11 | 68.9% |

The peak fractional deficit is slightly higher for 218 than 215
(5.47% versus 5.38%) even as the summed loss falls. A decision based
only on the largest fractional error would miss this. These comparisons
preserve the gravity and energy operators. They cannot establish a
converged thermal history or the runtime of a coupled calculation.

### Coupled outward-grid experiment

From a clean science-grid-ramp checkout at 4f5d6d60 with the existing
Julia cache, use absolute paths to D (this integration documentation
directory), the native grid873/z209 reference, a new output path and
the input tables. This launches a fresh z19 experiment.

    sh "$D/run_outward.sh" "$NATIVE209" "$OUT" "$LIT"

The 218-zone choice gives the smallest summed loss of the tested
frozen profiles at step 7274. Compare with both 209-zone runs. All
three retain the four-way central subdivision, the same timestep
tolerance, H₂ transfer and continuum settings and compatible gravity
work. The new grid keeps the fine grid through face 145. Its 24
graded shells span 15 old coarse shells. No temperatures or velocities
are copied from an evolved model.

After two steps, verify the original step-zero mesh against the analytic
construction and require matching config and boundary files. Check the
centre and ordered masses and radii. Compare enclosed mass and velocity
at shared exterior and interior faces. Tolerances are initialization
checks only. The relative radius allowance of 1e−13 covers roundoff in
logarithmic face construction. Common mass and velocity allowances
(1e−10 relative and 1e−7 cm/s absolute) leave room for summation and
profile interpolation at the precision observed in the 209-zone pair.
On that pair, 202 shared nonzero faces gave maximum relative mass
difference 3.02e−12, velocity difference 2.28e−13 cm/s and exact radial
agreement with the constructed ramp. Reproduce the control check with

    PYTHONPATH=scripts python3 -B "$D/outward_check.py" "$NATIVE209" "$GRADED209" 0

The launcher checks the checkpoint digest, step and thread counts at
both restarts. The experiment uses the same two scheduled stopping
times and step caps as the grid clock comparison. Inspect the reported
stop if a wall budget expires. A successful initialization is insufficient
to establish late accretion performance.

## Live comparison catalog

The integration viewer can pin nonconsecutive numbers in path order.
Use the integration checkout for the viewer, keeping the simulator in
its original checkout. To reproduce the selection on loopback use

    bin/titan explore --run-number 110 --run-number 108 --run-number 112 --run-number 113 --run-number 114 "$RUN110" "$RUN108" "$NATIVE209" "$BAND233" "$GRADED209"

Run 108 is the parent of Run 110 at step 681. Its later snapshots
are independent of the child. Keep 111 reserved for the historical
branch. Run 112 is the 209-zone control, 113 splits shells 117–140 in
two, and 114 uses eight graded shells. The pilot histories begin
at z = 19. Grid labels come from the recorded command arguments.
They describe the initial recipe, not the current physical resolution.

Use the printed URL ending in a slash with Playwright and Chromium.

    node test/explorer_grid_pair.cjs "$URL"

The mobile check selects 113 against 108 by physical time at step 10,
refreshes and checks that the selected profile exports all 233 shells.
At steps 4–12 the two histories agree exactly on accepted durations,
clocks, Newton and GMRES counts. Central temperatures differ by at most
2.63e−10 K. Raw mean solver times are 20.503 s for 113 and 20.509 s for
108. This interval only reaches 1.43e−5 initial free-fall times and
does not measure performance during collapse. Omit step 14 of 113 from
wall comparisons because its worker yielded the core for this browser
test. The run data and advancing clock were preserved.

### Comparing physical shells

In the Probe, Same radial shell uses the selected shell's inner and
outer radii in every matched profile, regardless of horizontal axis.
Within each contributing shell assume uniform density and temperature.
Weight density by the intersecting volume and temperature by gas mass.
The first interval starts at zero. Require complete coverage with strictly
increasing outer radii up to the target. Missing values in the overlap,
incompatible units and unresolved shells leave gaps. The comparison is
Eulerian. Gas can cross both boundaries. For a moving mass coordinate
use Track mass instead.

Shell CSV includes each contributing run's source and provenance,
step and two-word clock, signed offset in seconds from the selected
frame, bounds in solar radii, inclusive one-based zone indices,
mass-weighted temperature and volume-weighted density. Only resolved
rows are included. A sparse comparison waits for the requested profile
instead of drawing a different step with the selected label.

    node test/explorer_shell_mean.cjs
    node test/explorer_grid_pair.cjs "$URL"

The first test covers partial volumes, unequal densities, zero inner
radius, missing values, degenerate geometry, coverage and sparse loading.
At step 10, Run 113 shell 144 samples part of Run 108 shell 130.
In reverse, 108 shell 130 spans shells 143–144 of 113. The mobile
test checks both directions, data identity and a zero time offset.
The reverse temperature is 174.823562 K against 174.823530 K from the
Float64 checkpoints. The density agrees within 3 parts per million,
consistent with the rounding of stored log densities near −20.5.
These are checks of the display and export only. Omit steps 22 and 24
of Run 113 from timings because the worker yielded its core briefly.

### First separation of the accepted clocks

    python3 -B nested_clock.py "$RUN108" "$BAND233" --split
    python3 -B nested_clock.py "$RUN108" "$BAND233" 0 10 25 26 32 33 > nested_clock.csv

Run 113 and Run 108 have identical accepted durations through step 25.
At 26 the unconstrained PI proposal reproduces both accepted durations
using the recorded errors at 24 and 25. Multiply the last duration by
0.9 times the current error to power −0.55 times the preceding error to
power 0.20. No error or Newton retries intervene. The limiting quantity
at 25 is the HD abundance (chemistry component 6). The proposals differ
by −0.583 s (Run 113 minus Run 108), or −1.62e−14 reference free-fall
times. By step 32 central cloud density controls both estimates.
The maximum occurs in different shells, 82 and 97 respectively, with
errors 0.4224515812 and 0.4224515788. These are nearly tied on a broad
core. A changed index alone gives little information about accuracy.

[Profile comparison](nested_clock.csv) uses Run 113 snapshot times and
the Run 108 bracketing snapshots. Each shared outer face must coincide
exactly. Use velocity at that face, volume-average density over daughters
and gas-mass-average temperature and species fractions. The species
averages are profile diagnostics, without re-equilibration. Interpolate
each reference quantity in physical time using both words of the clock.
Age and bracket widths use Run 108's initial free-fall time. Within
shells 1–116, 117–140 and 141–209 report the signed difference at the
largest absolute deviation per field. Density and temperature use the
interpolated reference as denominator. Velocities use cm/s and fractions
are linear differences. Span is the absolute reference change over the
bracket at that same shell, in the same units. It gives context for
time resolution and is not an interpolation error bound.

At the last identical time the maximum absolute relative differences
are 4.68e−12 in density and 3.69e−12 in temperature. The test compares
two histories with different H₂ iteration settings as well as grids.
Run 108 uses secant iteration. Run 113 uses midpoint secant with a
local start and opaque-core screening enabled. The first 50 logged
stage rows in each run use one solve each. The largest recorded thermal
coupling metric is below 3.1e−10 in both. Compare against Run 112 when
available to isolate mesh effects.

[Live memory samples](startup_allocations.csv) were collected using
scripts/watch_allocations.py at five-second intervals on Run 113.
Steps 29–33, including the switch from HD to density, allocated 3.122 GB
cumulatively in 114.595 wall seconds. Collection accounted for 0.135 s
(0.117%). The process high-water mark remained 7.344 GB. This includes
startup compilation. It does not measure live heap size. The small
collection fraction does not bound time spent allocating or copying.

## Lyman column allocation check

The band derivative width is 25. In the old loop, checking the isotope
matrix size at runtime left a choice between Float64 and Dual inputs to
species_densities. Converting the fallback constants to the same type as
the live fractions removes that choice. No column integral, radiation
coupling, reaction rate or timestep policy was changed.

Run the focused test from the project root.

    julia --startup-file=no --project=. -t1 test/test_column_derivatives.jl

For the local comparison against 1226b0e8, use 209 shells with unit widths,
density decreasing linearly from 1e-3 to 1e-16 and the uniform composition
in column_inputs. Seed direction i of each input v with v/(1+i), including
radius. All six output vectors matched exactly including partials for
Float64 and Dual widths 1 and 25, both deuterium settings, both freezing
settings and with and without the isotope matrix. These are synthetic inputs.

With deuterium and freezing enabled, minimum mean times over five batches
of 200 warmed calls in the same process were as follows. Bytes exclude
preallocated input and output arrays.

| Width | Isotope matrix | Old µs | New µs | Old bytes | New bytes |
|---|---|---:|---:|---:|---:|
| 0 | yes | 0.58 | 0.58 | 0 | 0 |
| 1 | yes | 1.60 | 1.65 | 0 | 0 |
| 25 | yes | 153.84 | 32.07 | 1558304 | 0 |
| 25 | no | 23.14 | 22.78 | 0 | 0 |

This measures the column loop alone. The observed difference would save
only about 12 ms in 100 such wide calls. Exclude Run 113 step 40 from
wall timing because the grid worker lent its core to both checks.
The running simulations still use their original executables.

## Which accepted steps take the time?

    python3 -B limiter_cost.py "$NZ100" "$RUN110" > limiter_cost.csv

Use the same surface crossings and raw solver timings as comparison.csv.
The peak column names the largest normalized error on the successful
attempt. Its row includes the time of all attempts for those steps.
The rejected_peaks column counts the actual failing error checks within
that group. Newton failures have no error peak. This attribution does
not measure the execution cost of individual radiation or chemistry routines.
Offsets are k minus the accepted surface face index. Shell k spans faces k
and k+1, while velocities are face quantities. The 100-zone CSV saves
only the aggregate error. Its last interval contains just one whole step.

* From 0.01 to 0.1 solar masses, molecular fraction peaks account for
  31.34 of 48.93 wall hours. All are 1–3 shell indices beyond the surface.
  H₂ also drives 87 of 94 error retries.
* From 0.1 to 0.4 solar masses, optical energy (0.7551–11.2 eV) peaks
  account for 42.39 of 72.01 hours at offsets 33–60. Temperature drives
  90 of 164 error retries and optical energy drives 28. Changing retry
  logic alone leaves most of the optical steps untouched.
* From 0.4 to 0.44 solar masses, IR peaks take 1.55 of 9.18 wall hours
  for just 3.57 of 294 simulated days. Temperature peaks have moved
  outward to median offset 11. Keep the cold shells in the refinement
  check when testing whether the radiation pulses are resolved.

The 100-zone trajectory has 12 Newton retries and zero error retries
over the full interval. Its median normalized errors in the first two
windows are 0.049 and 0.130 versus 0.696 and 0.692. They are measured
against different tolerances. Neither the identity of its largest term
nor the effect of adopting its settings follows from those medians.

## Competing timestep errors

The [experiment ledger](../../../../../../RUNS.md) now records the
largest non-radiation term with the maximum curvature. Existing Run 110
and grid-worker files lack this measurement. Their endpoint snapshots
do not contain the TR gas stage. Use fresh replays for that comparison.
Exclude Run 113 steps 56 and 57 from wall timing because the experimental
worker yielded its core during the controller and restart tests.

## Central velocity reversals through half an initial free-fall time

    python3 -B central_wave.py "$RUN108" "$Z233" 0.5 > central_wave.csv

The [endpoint series](central_wave.csv) samples every accepted state
through step 76. Sample 77 interpolates between steps 76 and 77 to
land at half the Run 108 initial central free-fall time. The common
time unit is 35983529874075.22 s. The Run 113 value differs by 0.81 s
because its measured initial central density is smaller by 4.49e−14
in relative units. Normalize each density change to its own initial
value. The common outer face is at 1.0531701221932707e13 cm after
shell 140 on the parent and shell 164 on the refined grid. The inner
face has radius and velocity exactly zero at every sample.

Both runs start with inward motion. The central and outer rates
change sign in the following common brackets in initial free-fall units.

| From | To | New direction |
|---:|---:|---|
| 0.134134 | 0.143689 | Outward |
| 0.261868 | 0.270785 | Inward |
| 0.360055 | 0.367330 | Outward |
| 0.418619 | 0.429403 | Inward |

Rates are face velocity divided by radius and multiplied by the
reference free-fall time. The first nonzero radius estimates the
central limit. The largest absolute rate departure from that value
over all enclosed faces and samples is 3.50e−6. The maximum absolute
fractional departure from central density is 1.14e−10 and from
central temperature 4.22e−11. This expansion and contraction therefore
extends coherently through the entire refined region. It does not
show a separate hot cell at the origin. Both runs sample the same
large-scale initial cloud, so the comparison cannot distinguish a
remapping transient from a physical wave.

The regular spherical continuity equation predicts a central log
density change given by integrating −3u/r over time. The trapezoidal
integral from the first nonzero face is 0.112238 in both histories
at the common endpoint versus a measured 0.112114. The maximum
absolute difference through this interval is 0.000380. This check
includes endpoint quadrature and interpolation error. It is not a
finite-volume mass conservation residual. The lowest sampled central
density is 94.287% of the starting density. At the endpoint it is
111.864%. These early checks do not cover the subsequent chemistry
front or the accretion shock.

## Force resolution during the central reversals

From the integration checkout, use the Run 108 and 113 directories
with checkpoints and every Explorer frame through accepted step 77.
This includes the actual endpoint just beyond 0.5 initial free-fall
times, whereas central_wave.csv ends at the interpolated half time.

    d=docs/verification/perf-integration/opaque/pulse/accretion/eulerian100
    PYTHONPATH=scripts python3 -B "$d/wave_forces.py" "$RUN108" "$Z233" > forces.csv
    node "$d/wave_check.cjs" forces.csv "$RUN108" "$Z233" > wave_check.csv

The [comparison](wave_check.csv) covers the first 190 parent outer
faces. Each parent boundary inside the refined band maps to the
second daughter's outer face. The suffix flips records the first
sample on the new side of zero, counting a positive versus nonpositive
transition. The [examples](wave_examples.csv) show parent shells
1, 140, 176 and 186 at steps 41, 53, 63 and 69. Rate is face u/r
times that run's initial central free-fall time. Pressure, radiation,
viscosity, advection and net are signed momentum rates per dual mass
divided by the magnitude of inward gravity. Net includes advection.
A velocity derivative also depends on the changing dual mass.

**Two different precision measures.** With dual mass M, face area A
and gravitational acceleration g, the pressure difference required to
balance gravity alone is |g|M/A. Divide by the smaller adjacent Float64
pressure spacing for gravity_units. Divide the measured pressure
acceleration times M/A by the same spacing for pressure_units. In
the Explorer the precision ratio instead divides 2⁻⁵² times the
larger pressure by |g|M/A. Large Explorer values warn of poor
resolution. The two quantities need not be exact reciprocals.

The diagnostic uses checkpoint radii, densities, temperatures and
face velocities with Explorer Mach numbers, turbulent pressure ratios
and instantaneous forces. It checks that the state rounds to the
published profile and verifies the signed force sum within Float32
rounding. For these primordial runs the residual defines cₛ² = 5P/(3ρ).
Infer P from that identity and multiply by 1 + P_turb/P. The inferred
pressures determine the spacing only. Differences come from the
stored pressure acceleration. Reject a spacing if the inferred pressure
could straddle a power of two under the Float32 rounding allowance.
The browser calculation uses the Float32 profile geometry and velocities.
Its largest relative difference from the checkpoint-based precision
ratio was 5.14e−6. All 29,640 comparisons agree on whether the ratio
is at least one. This checks the display calculation, not the absolute
accuracy of the pressure gradient.

On both grids the gravity-balancing difference stays below one
spacing on outer faces 1–55, straddles one on face 56, and remains
above one from face 57 through 190. One spacing is still too little
for a precise force. At step 41, Run 113's first face needs about
0.00157 spacings but the pressure term corresponds to −2 spacings.
The first-face net momentum rate changes sign 39 times in Run 108
and 31 in Run 113. Interpreting these as physical accelerations
would overstate central oscillations.

At the outer edge of parent shell 140 the required difference is
over 36,000 spacings on both grids. In Run 113 at the four velocity
reversals the pressure term is respectively 1.512, 0.069, 2.198
and 0.406 times inward gravity. Net is +0.512, −0.932, +1.193 and
−0.594. Pressure support varies enough to account for the direction
changes there. All common faces through parent 179 share the same
velocity reversal steps. The net momentum rate switches outward at
step 34 on parent 186, 35 on 184, 36 on 182 and 39 on 140. However,
parent 140 already had a shorter outward episode on steps 33–35,
and the later switches have different orderings. The data do not
establish a unique source or propagation speed. No force term was
smoothed or removed.

## Can more accurate EOS evaluation recover the first-face force?

Use the Run 113 project at df80c158 as BAND and the verified molecular
data directory LIT. Use one thread. The input hashes are recorded in
[pressure_wave.csv](pressure_wave.csv). Choose a new file for the Julia
output. The Python check reads the archived CSV and requires the actual
checkpoints and Explorer frames.

    d=docs/verification/perf-integration/opaque/pulse/accretion/eulerian100
    julia --startup-file=no --gcthreads=1 --project="$BAND" --compiled-modules=existing "$d/pressure_wave.jl" "$Z233" "$LIT" new.csv
    cmp new.csv "$d/pressure_wave.csv"
    PYTHONPATH=scripts python3 -B "$d/check_pressure_wave.py" "$Z233" > verified.csv
    cmp verified.csv "$d/pressure_gravity.csv"

For the initial state and the four sampled velocity changes, evaluate
both sides of six interior faces. Here k labels the inner shell, so
k=1 means the first positive radius. The existing pressure audit
reproduces the Float64 gas EOS exactly and keeps the atomic model
outputs at their original precision. The Python check independently
reconstructs the exact pressure difference from the two Float64 values,
verifies the component sum and reproduces all 30 published pressure
accelerations at Float32 precision.

Raw pressures and spacing are in dyn/cm². The other pressure columns
in the raw file are in units of that spacing. Starting at the outer
shell, substitute the inner shell density, temperature, chemical
fractions and nuclear abundances in that order. The residual change
uses the inner shell atomic outputs and turbulent pressure. The
contributions are order dependent. The sum gives the high precision
jump from the stored inputs. The density-tail alternative adds both
stored mass-density remainders before reevaluating. No checkpoint or
solver equation is modified. All reported terms agree after rounding
to Float64 at 256 and 512 bits. The largest change between 128 and
256 bits was 1.52e−23 spacings or less.

[First-face pressure acceleration divided by inward gravity](pressure_gravity.csv),
outward positive, with the last column showing sensitivity to increasing
only the inner temperature by one Float64 spacing.

| Step | Stored | Wide EOS | Wide with density remainders | Temperature sensitivity |
|---|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 676 |
| 41 | −1270 | −1210 | −1466 | 673 |
| 53 | −2149 | −805 | −970 | 679 |
| 63 | 646 | 314 | 714 | 674 |
| 69 | 672 | −54 | 5.90 | 676 |

At step 41 the density and temperature contributions are −4540.43 and
+4527.18 pressure spacings. Nuclear abundance changes add 10.50 and
chemistry adds 0.84. Gravity requires just 0.00157. The pressure
difference between the already rounded operands is exact here.
Reevaluating the EOS with wider arithmetic cannot reconstruct an
accurate gravity-scale force from those stored inputs alone. Adding
the density remainder alone does not stabilize even the sign at step
69. The result is a conditioning test, not a measurement of the exact
physical force. It does not establish that the integrated momentum
is wrong by the endpoint force ratio.

At the outer edge of shell 164 the largest change between the stored
and wide EOS accelerations is below 0.000044 times gravity in these
samples. The large-scale reversal survives this test. Before considering
a production change, test whether a pressure increment can be retained
through the coupled update and restart while preserving energy and
the thermal and compositional derivatives. No new threshold or force
replacement follows from this diagnostic. Exclude Run 113 steps 95
and 96 from wall comparisons while the grid worker yielded a core.

## Does a lost pressure difference survive the implicit update?

    PYTHONPATH=scripts python3 -B "$d/pair_balance.py" "$Z233" > pair.csv
    cmp pair.csv "$d/pair_balance.csv"
    PYTHONPATH=scripts python3 -B -m unittest discover -s "$d" -p 'test_*.py'

The [30 cases](pair_balance.csv) reuse the checkpoint hashes above, the
next two accepted durations and the saved inward gravity magnitude g.
This is a manufactured acoustic test. Freeze geometry, dual mass M and
gravity. Hold both exterior faces fixed. Release the shared face from
rest with uniform pressure P equal to the left effective pressure.
Use K = 5P/3 as a single ideal gas bulk modulus for this test. This
omits separate turbulent, chemical, radiative and advective responses.

With area A, volumes V and outward velocity u, set a = A/M and
b_i = KA/V_i. Then du/dt = a(P_L − P_R) − g, dP_L/dt = −b_L u and
dP_R/dt = b_R u. The volume weighted mean pressure stays fixed.
For ω² = a(b_L+b_R), define z = a(P_L − P_R)/g − 1 + iωu/g.
The acoustic energy relative to equilibrium is M(g/ω)² |z|²/2.
TR-BDF2 damps it by the squared modulus of the stability function
applied to iωΔt. Compare this Float64 update to an independent
80-digit solve of both stages in velocity and absolute pressures.
Vary only the representation between steps. No Titan checkpoint is
rewritten and no production restart path is exercised.

The three relative errors divide the final complex error magnitude by
the reference amplitude. Absolute pressures lose about one gravity of
support at face 1 between steps. At step 41 this gives a relative error
of 4.11e7, yet the reference amplitude is only 5.10e−16 and the second
velocity error is 1.99e−22 cm/s. The largest absolute velocity error
across all pairs is 5.08e−12 cm/s. Retaining shell pressure changes
relative to P gives a maximum relative error of 8.96e−9 or less.
Carrying z directly reduces it below 1.67e−15.

This distinguishes a real loss of force precision from evidence of
a large propagated velocity error. The isolated stiff mode damps very
strongly. It cannot bound errors projected onto slow modes of a coupled
grid, or account for EOS input rounding. Check the measured reversal
across mesh variants before changing production state or restart storage.

## Acoustic reach of the initial velocity reversals

    PYTHONPATH=scripts python3 -B "$d/wave_origin.py" "$RUN108" "$Z233" > origins_check.csv
    cmp origins_check.csv "$d/wave_origin.csv"
    PYTHONPATH=scripts python3 -B "$d/central_wave.py" "$RUN108" "$Z233" 1.4 > extended.csv

Through step 110 both grids show the same four sign changes at the
first free face. The [sampled peak rates](wave_origin.csv) between
changes agree within 2.1e−10 in initial free-fall units. At 1.4 such
times both have central rate −0.42680042, density 1.3977063e−20 g/cm³
and temperature 202.3004 K.

Estimate the radius reached at time zero by integrating the inward
gas characteristic dr/dt = u − c backwards from the origin at each
end of each sign-change bracket. Recover sound speed from the exported
Mach number and checkpoint velocity. Use shell mean velocity, average
the two endpoint speeds in time and integrate crossings of each fixed
shell explicitly. Time sensitivity is the larger change in the upper
endpoint radius when using either endpoint speed alone throughout
each interval. It is below 0.17% in these samples. This does not
measure spatial error, radiative propagation or implicit solver coupling.

| Reversal | Initial reach (10¹⁸ cm) | Parent shell at upper endpoint |
|---:|---:|---:|
| 1 | 0.677–0.725 | 187 |
| 2 | 1.266–1.305 | 189 |
| 3 | 1.719–1.752 | 190 |
| 4 | 1.975–2.021 | 191 |

All estimates lie within the initial outward velocity band (parent
faces 184–195). This permits acoustic communication from the band
without establishing the cause. The two grids have identical shells
there. To test spatial sensitivity, the existing df80c158 pilot can
use `--nz 219 --refine-band 182 191 2` in place of the 233-zone
selection. Include the inner sign transition and leave shell 192
unsplit. Its initial enclosed mass rises from 69.73149 to 126.79960
solar masses across the 72.48364 support threshold. Splitting it can
move the fitted boundary. Verify the realized join, fitted support
fraction and initial profiles before attributing changes to resolution.

### Outer velocity band pilot

From the clean df80c158 checkout use absolute paths. BASE is the native
209-zone pilot at that revision, LOG its captured initialization output,
OUT a fresh directory and d the directory containing these diagnostics.

    sh "$d/run_wave.sh" "$BASE" "$LOG" "$OUT" "$LIT"
    PYTHONPATH=scripts python3 -B "$d/wave_origin.py" "$BASE" "$OUT/z219" --nz 219 --age 0.5 > wave219.csv

The comparison needs both histories through half the initial parent
free-fall time. The run targets 2e13 s to include that crossing, with
a two-hour wall budget after the two-step initialization check. An early
stop requires inspection. The extra shells halve log spacing in parent
shells 182–191 only. The new pilot shares the same support mass request.
Read initial.json for both realized support fractions, the free-fall
time ratio, and changes in enclosed mass and velocity at common radii.
These quantify the refit of the initial state. A changed join, exterior
flow or parent radius aborts continuation. Retain the initial log.

Exercise the same checks on the earlier inner refinement using Run 113
and its initialization log.

    PYTHONPATH=scripts python3 -B "$d/band_check.py" "$BASE" "$Z233" "$LOG" "$LOG233" 117 140

This recovers support fraction 0.7342311881111486 in both inputs, join
mass 2.5213720400022378e35 g and zero velocity difference on common
faces. The largest relative enclosed mass difference is 4.53e−14.
These figures apply only to the inner refinement.

## Does shell 133 also cool in the unscreened calculation?

    PYTHONPATH=scripts python3 -B "$d/cold_phase.py" "$RUN110" "$S" 7190 120 100 80 60 54.5 50 40 37 36 35 34 33 32 31 > check_phase.csv
    cmp check_phase.csv "$d/cold_phase.csv"

[Crossings](cold_phase.csv) use Run 110 through 7190 and the screened
only6046 replay through 7274, both from step 7155 on the falling branch.
Check HDF5 state, controller and metadata at the common 6046 checkpoint,
the fixed grid, boundary and configuration except h2_opaque_core. Solver
revisions also differ. Do not interpret the difference as an isolated
measurement of screening error.

Use linear interpolation of accepted endpoints, subtracting compensated
clocks relative to Run 110 step 7155. Steps denote the right bracket.
Delay is Run 110 time minus screened time at fixed T133. The same-time
temperature difference is screened minus Run 110 at the latter's crossing.
All other fields match T133. Density is a fractional change and abundances
are absolute differences, both screened minus Run 110. Temperatures use K,
times s and positive H₂ line heating erg/g/s. Drain is the ratio of spatial
gravity plus kinetic losses to compression, as in drain.py, interpolated
as a ratio. This omits advection of internal energy and other sources.

The last three columns add intermediate TR temperatures wherever T133
was the accepted error peak. Check both endpoint temperatures before
using the intermediate value. Subtract opposite ends of the two sampled
brackets for lower and upper delays assuming monotonicity between samples.
These are sampling intervals only. They do not bound integration error.
At 32 K they overlap zero. At 31 K the estimated delay is 11395 s with
a sampled interval of 1353 to 18248 s. At the Run 110 crossing the
screened gas is 0.87 K colder. At matched temperature the density differs
by 0.00245% and shell 142 is 0.86 K warmer in the screened run.

At 31 K the two crossing steps take 20424 and 20364 simulated seconds.
Spatial mechanical losses in shell 133 exceed compressional heating by
factors of 79.50 and 79.50. H₂ lines supply about 129 erg/g/s of heat in
both. Run 110 switched from T142 to T133 as the peak at step 7186 and
accepted steps 7186–7190 without retries. This establishes that the
cooling and timestep contraction occur even with core screening absent.
It does not establish that Run 110 will reach the replay's later minimum
or reproduce its radiation pulse.

## Momentum reconstruction and the mechanical loss estimate

    PYTHONPATH=scripts python3 -B "$d/momentum_compare.py" "$RUN110" 7114 7190 > check_momentum.csv
    PYTHONPATH=scripts python3 -B "$d/momentum_compare.py" --freefall > check_freefall.csv
    cmp check_momentum.csv "$d/momentum_compare.csv"
    cmp check_freefall.csv "$d/momentum_freefall.csv"
    node test/explorer_gravity_math.cjs
    node test/explorer_gravity.cjs "$URL" "$d/transition.csv"

The Explorer shows two estimates evaluated on one fixed spherical
snapshot. Run 110 uses van Leer velocity slopes. The integration
checkout at 67f51d94 uses the squared slope ratio and energy cap in
ResidualAssembly._resid_uz_avchi_range!. The reconstruction affects
both the momentum flux and the kinetic energy returned to the gas.
These plots hold the state fixed and change only the latter calculation.
Do not add the two curves or interpret either as an accepted-step budget.

In the [checkpoint comparison](momentum_compare.csv), heating is in
erg/g/s. For mean mass flux F across the shell, velocity difference du
and outward minus inward excess kinetic flux D, the limited power is
|F| du² (1/2 − phi) − D. The independent browser calculation instead
computes the transported velocity. Both retain the solver's smoothing
constants. At step 7190 in shell 133 the estimated heating drops from
9539 to 578 and the mechanical loss ratio rises from 79.69 to 88.51.
The limiter alone cannot remove the loss on this frozen profile.

The limited_frame column repeats the calculation using Float32 log
radii, densities and velocities reconstructed from shell means. Shell
133 gives 578.4034 versus 577.6554 at full precision, a 0.13% difference
in the small residual. The mobile CSV test checks the arithmetic against
the same inputs to one part per million with a 1 erg/g/s scale at zero.
It separately checks export error within 0.1% of the larger kinetic term
and each loss ratio within 0.1% of the full precision estimate. These
are fixture checks. Cancellation prevents a general relative guarantee.

For the [analytic tracer](momentum_freefall.csv) use the same definitions
as the smooth pressureless reference. At the original spacing the
combined specific energy change in GM₀/R units is −0.06094 with van
Leer and −0.06343 with the energy limiter. With eight shells the delayed
jump gives −0.04784 and −0.04969, versus −0.03320 and −0.03494 on the
equal-count ramp. Refining the ramp by 16 reduces the magnitudes to
0.000130 and 0.000145. This is a spatial operator test. The coupled
mesh experiments must still measure changes in the actual inflow.

## Exact binding of a constant-density shell

    PYTHONPATH=scripts python3 -B "$d/shell_binding.py" "$RUN110" 6046 7114 7190 > check_binding.csv
    cmp check_binding.csv "$d/shell_binding.csv"

This [offline comparison](shell_binding.csv) changes only how the
fixed-grid binding functional weights mass within each gas shell.
For inner and outer radii a,b, define x = a/b, s = 1+x+x², interior
mass m and shell mass d. Integrating −G M(r) dM/r with uniform shell
density gives

    U = −G d (A m + B d)
    A = 3(1+x)/(2 b s)
    B = 3(2 + 4x + 6x² + 3x³)/(10 b s²).

These forms avoid subtraction of nearly equal radii. For a face with
enclosed mass M, adjacent shell masses l and h and outward flux F, the
rate of change of enclosed mass is −F. Differentiating the two affected
shells gives the following contribution to the binding energy rate.

    F G [(A_left − A_right) M + (2 B_left − A_left) l
           + (A_right − 2 B_right) h]

Checks include the uniform sphere energy −3GM²/(5R), differences of
volume-averaged potential including the innermost shell, and simultaneous
mass transfers of both signs. A centred difference is exact in real
arithmetic because this functional is quadratic in the enclosed masses.
No finite-step ledger or production gravity operator is changed.

There is a tradeoff even in the analytic point-mass limit. On a uniform
log grid of width w the exterior shell coefficient is A evaluated at
(r,r exp(w)) and the interior coefficient is exp(w) times larger.
Dividing their difference by the nodal jump sinh(w)/r gives

    shell release / nodal release = 3 / (1 + 2 cosh(w)).

This ratio is below unity for every positive w, independently of the
common mass flux. The nodal rule already underestimates release in
smooth free fall. Exact shell integration therefore increases the
deficit in that region.

Peak columns give the largest absolute fractional deficit at sampled
inner faces. Combined columns sum spatial gravity, van Leer kinetic and
viscous heating times the shell transit time, including both bounding
faces of each shell. Tracer rows use the exact transit time and GM₀/R
units from the smooth pressureless reference. Run 110 rows use shell
mass over absolute mean mass flux and erg/g. These are frozen profiles,
excluding the external halo, pressure work, internal energy advection,
radiation and changes in the flow during transit.

At the original jump the tracer peak falls from 23.22% to 13.85%,
but the combined loss falls only 3.5%. On the uniform coarse grid
the loss rises from 0.03212 to 0.04805. At Run 110 step 7190 the loss
across shells 144–145 falls from 1.909e11 to 1.217e11 erg/g while
the loss across shells 146–148 rises from 0.793e11 to 1.227e11.
Shell 133 alone worsens from 7.90e9 to 8.70e9. Across shells 133–148
the reduction is only 6.6%. Keep the original binding for the coupled
mesh comparison. Changing only the binding quadrature cannot resolve
the smooth-flow inconsistency on both grid regions.

## Nuclear mass fractions at the onset of burning

    PYTHONPATH=scripts python3 -B "$d/isotope_inventory.py" "$NZ100" "$RUN108" "$RUN110" > check_inventory.csv
    cmp check_inventory.csv "$d/isotope_inventory.csv"

The [extrema and neighbouring samples](isotope_inventory.csv) come from
every 25th checkpoint through step 4275 for eulerian_abn02_death_nz100
and through 7175 plus 7190 for the 209-zone lineage. Append `--all` for
all 461 samples. Check the parent and continuation state, metadata
and controller at 681 with h5diff. These trajectories reach different
physical stages. They do not form a resolution pair.

Use the 19 mass numbers from Composition.jl. At each shell compute
e = sum(Aᵢ Yᵢ) − 1 with compensated summation including the subtraction.
Report e at the largest absolute error and at the centre. Integrate e
and |e| separately with the enclosed mass differences. H1 and D deficits
and He3 and He4 gains are differences from the homogeneous initial
fractions integrated over the current gas mass. This removes the leading
contribution from accretion of unchanged composition. It does not track
processed material crossing a boundary. The worst_dY columns use changes
of number abundances in the current worst shell relative to the initial
mixture. The shell can change between rows. No cell has been normalized.

At step 1425 in the 100-zone archive shell 22 spans 0.003561–0.003800
solar masses and has T = 6.936e6 K. The local excess of 3.508e−6 is
9.26% of the initial D mass fraction. Proton and D number abundances
have fallen by 2.075e−5 and 1.895e−5, while He3 has risen by 2.072e−5.
By contrast the domain integrated proton loss, half the D mass loss and
one third of the He3 mass gain are respectively 0.000781679, 0.000781675
and 0.000781678 solar masses. The near agreement is expected for pure
p + D → He3 capture. It does not validate local burning or transport.
The peak central error occurs later at step 2475 and is 1.201e−7.

The step 1425 configuration records balanced isotope fluxes. These
preserve a donor sum at a face and cannot repair an existing cell error.
To isolate the origin, replay from before the rise between steps 1300
and 1325 with accepted isotope residuals, positivity projections and
stage histories recorded. Separate incoming composition and mixing
from reaction source terms. The snapshots alone cannot identify the
mechanism. The 209-zone calculation reaches only a 4.67e−13 peak
absolute local error in this sample and has yet to probe comparable
burning. Its small integrated proton deficit is below the absolute
inventory error and should not be read as evidence of nuclear burning.

### A timescale check on deuterium depletion

    PYTHONPATH=scripts python3 -B "$d/deuterium_clock.py" "$NZ100" > check_deuterium.csv
    cmp check_deuterium.csv "$d/deuterium_clock.csv"

The [frozen rate comparison](deuterium_clock.csv) uses the recorded
accepted duration and endpoint τ = 1/(ρ Yp rate_dp(T/10⁹ K)), with the
rate from NucNet.jl at 82ab0736. Temperature is in K, density in g/cm³,
d is the D number abundance and both times are in seconds. Omit plasma
screening, D production, mixing and transport for this timescale estimate
only. At step 1425 in shell 22 the local estimate is 171201 s against
353093700 s of evolution. A hot endpoint need not represent the whole
step. These ratios cannot establish a timestep restriction on their own.

For constant decay with z = Δt/τ and γ = 2 − √2, the TR stage multiplies
the initial abundance by (1 − γz/2)/(1 + γz/2). The BDF stage yields
a final abundance relative to the initial one of
[1 − (1 − γ)z]/(1 + γz/2)². This becomes negative above z = 1 + √2
even though the exact solution stays positive. The stage factors in the
table describe this scalar equation only. The actual calculation solves
the network together with advection and mixing. A negative extrapolated
BDF history can be admissible if incoming material or production supplies
enough D. Inspect the signed residuals of the accepted states.

### Replaying the depletion front

Use the archived 82ab0736 source and environment prepared for the
Newtonian paired trial above, including its patched Manifest.toml.
Use a fresh PAIR directory name. The driver creates it. The input
digest is pinned in isotope_replay.jl. No source edits to Titan are
needed. As for the earlier replay, use a single Julia and BLAS thread.

    julia --startup-file=no --gcthreads=1 --project="$OUT/src" --compiled-modules=existing \
        "$d/isotope_replay.jl" "$NZ100/ck/ck_0001300.h5" "$LIT" "$PAIR" > pair.log
    PYTHONPATH=scripts python3 -B "$d/isotope_stages.py" "$PAIR/extended.csv" > extended_stages.csv
    PYTHONPATH=scripts python3 -B "$d/isotope_stages.py" "$PAIR/underflow.csv" > underflow_stages.csv

Start each trial from the same unmodified state with fresh solve and H₂
workspaces. Recreate the boundary with the original sinh grid recipe
and verify exact radii. Retain TOV 1PN gravity, the timestep controller
state and balanced isotope transport. Set nchunks to one. Vary only
solver.isotope_projection. Target the high word of the archived step
1325 clock, 0.0003302091 s short of the archived two-word time. These
are separate experiments. The driver's original in-memory approximation
and linear solver caches cannot be inferred from a checkpoint.

After each accepted TR-BDF2 step, evaluate the isotope equations at
both stages with zero Newton increment. Rebuild the BDF conserved
history from the initial and TR states. The residual probe uses
_line_snapshot in preparation mode. The isotope rows depend on the
stage state, rates, mixing and advection and require no incident line
field. Each residual is multiplied by the stage duration parameter h
and divided by the current zone mass. Use h = γΔt for TR and
h = (1−γ)Δt/(2−γ) for BDF. The raw output includes the first four
isotope rows and the sum over all 19 weighted by their mass numbers.

In the reduced tables peak is the one-based zone of largest absolute
weighted residual sum. D_residual includes the mass number 2 there.
Negative counts refer to the input D history across all zones. Worst
and defect report the zone and signed value of maximum |ΣAY−1|.
Inventory is the signed integral of this defect in solar masses.
For the step comparison weight the TR residual integral by 1+B with
B = (1−γ)²/[γ(2−γ)] and add the BDF integral. Compare this step_source
to the measured step_change in inventory. The first change is omitted
because the table begins with a TR stage. Differences include the gas
continuity residual, boundary transport of any composition defect,
and finite precision. An isotope residual sum alone is not an isolated
measurement of any one of these terms.

The [archived clock](isotope_clock.csv) is drawn from the original
Explorer perf.csv, steps 1300–1325 inclusive. Both words and the
duration are retained. The sum of the two previous words and dt minus
both new words is zero with math.fsum for every row. The 4294-step
run was moved to eulerian_abn02_death_nz100_prev_4294_full during
the replay. Its saved input has the same SHA-256 digest. Use that
archive for NZ100 and its explorer_data_backup for perf.csv.

For an independent prescribed-duration comparison append `prescribed`
after PAIR, with a fresh output path. This option replaces the proposed
dt_next in the private replay only. It retains the solver rejection
checks and aborts on departure from the requested durations or two-word
clocks. It is unsuitable for continuation of the flagship run.

**First adaptive depletion event.** The first step matches both clock
words and the 14 Newton iterations of archived step 1301. The next
duration differs, 1.96648e8 s versus 3.86257e8 s. The step numbers
below belong to the replay. Do not identify its states with the same
step numbers in the original trajectory.

Through 1322 the largest absolute stage residual summed with mass
numbers is 1.75e−12 or less. At 1323 in zone 26 the TR input D
abundance is 3.95279e−8 and the output is 2.80595e−15. The D residual
times two is +5.92455e−8, essentially the entire local sum. The BDF
history then contains −8.15908e−9 D. Its output remains at the TR
abundance with a further +1.63679e−8 mass fraction residual from D.
This history cannot explain the earlier TR error. The accepted BDF
state has a local excess of 8.45248e−8.

The whole-grid signed defect rises by 2.34269e−10 solar masses during
that step. The stage residuals account for 2.34220e−10 solar masses
(99.98%). D alone accounts for 100.18%, partly offset by other rows.
At 1328 the largest local defect is still 7.61e−8 in the same zone,
even though the largest absolute BDF weighted residual sum there or
elsewhere is below 1.47e−13. Small residuals at a later step do not
repair an earlier inventory defect. The extended method gives this
depleted D abundance a residual weight Y/1e−8 of 2.81e−7. A low weight
can conceal a substantial residual. The data do not record the active
projection mask and cannot establish which acceptance path was taken.

The [extended stage table](extended_stages.csv) reaches the target at
step 1332, taking 32 accepted steps versus 25 in the archived trajectory.
At the endpoint, shell 26 has the largest remaining local defect in both
states. Direct evaluation of the stored isotope abundances gives
6.68036e−8 at 4618059 K in the replay and 4.07084e−8 at 4618176 K in
the archive. This reproduces the location and sign of the mismatch
without reproducing its magnitude. The stage table uses ρ times volume
and a direct Float64 sum in the solver's network order. The independent
inventory uses differences of enclosed mass and compensated sums.
Expect roundoff differences in the global integral over 7256 solar
masses. The minimum detectable global error is not set by the density
of the burning shell alone.

The local 1200 s slot included compilation and expired during the
underflow trial after seven complete steps. All 1400 saved zone-stage
records through 1307 were byte-identical to the extended prefix. That
comparison ends before depletion and gives no evidence for or against
the alternative projection at 1323. The prescribed option was added
after launching the adaptive test. Its input clock has been validated,
but no prescribed result is claimed here. Run 113 yielded its CPU
after step 166 and resumed after the timeout. Exclude step 167 from
timing comparisons.

## Fresh nz100 launch on December 30

    python3 -B live_cost.py "$FRESH100" "$RUN108" "$RUN113" > live_cost.csv

The directory eulerian_abn02_death_nz100 was reused. For this sample step
90 has central density 1.048160e-12 and wall time 5.8994 s. The earlier
4,294-step history supplies age_cost.csv only in this comparison. Rerunning
on a longer history adds completed windows. Use completed CSV rows and the
initial HDF5 checkpoint. Run 108 supplies the pre-fork history of Run 110.
Run 113 is the 233-zone grid trial. The first short window excludes its
paused step 167. Whole steps after each lower crossing through the first
upper crossing include retries and exclude first-step compilation. Each
end time is divided by that cloud's own initial central gas free-fall time.
Different starting profiles preclude measuring a common collapse delay.

For the 1e-13 to 1e-12 g/cm³ window the endpoints agree in density to
0.051%, but starting densities differ by 11%. At the upper crossing the
fresh step 90 and Run 108 checkpoint 342 have central molecular fractions
0.8618933 and 0.8613676. Their mean accepted durations differ by a factor
1.28, mean wall costs by 22.2 and simulated seconds per wall second by
28.4. Neither rejected attempts. The fresh checkpoint 75 has dterr_rtol
0.02 and four chunks versus 0.0003125 and one chunk in Run 108. The logs
cannot separate resolution, solver version, parallelism and machine load.

## Deuterium residual and isolated retry experiment

    PYTHONPATH=scripts python3 -B "$d/deuterium_residual.py" "$PAIR/extended.csv" > deuterium_residual.csv

For each zone and accepted stage divide |Rd| by the largest of the
absolute input abundance, output abundance and trace weight. Rd is the
D number equation times stage duration divided by endpoint gas mass.
This diagnostic retains the input scale at depletion and allows a signed
BDF history. It does not weight the residual by the depleted output.
It measures equation closure, not truncation error.

At the replay defaults (trace 1e-8, Newton tolerance 1e-6), six of
6400 rows exceed tolerance, three in each stage. Three of the six
negative histories pass this screen. The largest ratio outside steps
1323 and 1324 is 9.27e-9. Varying both scales independently by factors
of ten flags five to ten rows, always at those same two steps. This
single replay cannot establish an acceptance policy for other isotopes
or for near-equilibrium burning.

For an isolated experiment use a fresh copy of the 82ab0736 source
and matching manifest described above. Place isotope_replay.jl and
isotope_clock.csv at its root. From there run

    git apply "$d/deuterium_retry.patch"
    julia --startup-file=no --gcthreads=1 --project=. --compiled-modules=existing isotope_replay.jl "$INPUT" "$LIT" "$OUT" adaptive

Use the same single-thread settings and checkpoint 1300. The patch
checks the final H₂-coupled stage snapshot before committing IR history,
including the native retry path. D_retry lines record state step, theta,
stage duration, shell, signed Rd and scale. The driver requires TR-BDF2
and stops on a backward Euler fallback or failure to reach the target
within 60 accepted steps. Keep any such log as a failed trial. Compare
the endpoint inventory, stage residuals, temperature and step count
against the adaptive extended replay at the same clock. The experiment
is queued. No successful guarded trajectory has been demonstrated.

## Explorer nuclear mass fraction error

New full-network frames store baryon_error = Σ AᵢYᵢ − 1 per shell. The
writer uses compensated Float64 summation including the subtraction,
then rounds the signed result once to Float32 (four bytes per zone).
It includes any initial offset and measures the state, not the residual
created by an individual stage. Use the inventory and stage audits above
to investigate a peak. Old exports retain their original binary layout
on restart. Their rounded subset of logged abundances cannot recover
this field. Use a fresh checkpoint export to obtain it.

Under Nuclear Composition Profiles select the peak to probe its zone.
History fields baryon_peak and baryon_zone select the signed error at
the largest absolute value in each complete profile, breaking ties inward.
The shell may move between frames. Profiles missing a shell value have
no peak. The profile CSV retains the sign of each shell's error.

Run from the project root with a one-thread Julia environment. The
optional browser input below uses the archived 100-zone step 1425.
The browser test supplies synthetic coordinates and two additional
profiles for negative peaks, ties and missing values.

    julia --project=. test/test_explorer_baryons.jl
    julia --project=. -e 'using Titan,HDF5; y=h5read(ARGS[1],"state/Y_nuc"); write(ARGS[2], Float32[Titan.ExplorerFrame._baryon_error(y,k) for k in axes(y,2)])' "$NZ100/ck/ck_0001425.h5" "$OUT/error.f32"
    node test/explorer_baryons.cjs "$OUT/error.f32"

The shell 22 peak was +3.508073958408982e-6 before export. All 100
Float32 values matched the independent Python math.fsum calculation
byte for byte. The mobile test checked the peak selection and both CSVs.
The legacy Run 110 gravity test passed at steps 7114 and 7190. Exclude
Run 113 steps 192–194 from timing comparisons because worker pauses
during validation affected these steps.

## Fresh collapse through dissociation and backward Euler

    python3 -B dissociation_modes.py "$FRESH100" "$NZ100" "$RUN108" > dissociation_modes.csv

FRESH100 here is the new launch through step 232. SHA256 of the header
and first 232 data lines of steps_eulerian.csv is
39afefaf27b417546ad439ff2ec59976ce9e329aefb9673d469ad7948268d06d.
NZ100 denotes the archived 4294-step trajectory. Run 108 is the parent
of Run 110. Its H₂ and H⁺ profiles agree after Float32 conversion with
the original checkpoints on both sides of all seven upper crossings.

Use the first observed upward crossing of each central gas density
in g/cm³. Compare temperatures and chemical fractions by linear
interpolation in log density. Count whole steps ending after the lower
crossing up to and including the upper crossing for cost, throughput
and backward Euler (BE) shares. be_total includes be_fallback. Sum dt
because the other driver's printed absolute clock loses precision.
min_s and max_s place each crossing anywhere in its bracketing step.
These bounds assume no unseen earlier excursion. interpolated_s assumes
log density is linear in time within each crossing step.

Between 1e-8 and 1e-3 the fresh 100-zone and Run 108 whole-step durations
agree to 0.04%, but the interpolated durations differ by 5.3% and the
brackets overlap. The fresh run achieves 56.2 times the throughput.
At 1e-3 its H₂ fraction is 0.09483 versus 0.10125. No BE steps occur
in this interval in any of the three histories.

Between 1e-3 and 0.01 the fresh run takes at least 143865 s and the
archived run at least 145321 s versus at most 97562 s for Run 108.
Both 100-zone histories therefore evolve more slowly in physical time
here. The fresh run advances 18.1% of this whole-step duration with BE
and 67.4% in the following four-step interval to 0.015. Neither older
history uses BE in either interval. BE alone cannot explain the shared
delay. The clouds, grids, controller settings and source differ. Test
the crossing times with identical inputs and timestep refinement before
interpreting the delay as physical.

Upstream c5ab5141 returns mode be for several controllers. In
src/solver/Trbdf2.jl the change measure can include nuclear abundances
and shell weights, and secular BE divides by tolerance. The fallback
zero is a placeholder. The CSV does not identify the secular branch
and does not prove which revision generated the fresh history.
The Explorer now labels the raw BE value without inferring a formula.

## Run 113 at 3.75 initial central free-fall times

    python3 -B nested_clock.py "$RUN108" "$BAND233" 195 204 205 > nested_target.csv
    python3 -B nested_curvature.py "$RUN108" "$BAND233" 205 > nested_curvature.csv

The 233-zone run stopped at the requested clock in step 205 with central
temperature 278.35 K. Step 204 was only 2.16e-8 of a reference bracket
past Run 108 step 204. The maximum relative differences in shell density
and temperature were 3.03e-10 and 2.13e-10 at that time.

The shortened final step lands 64.34% through the reference bracket.
Linear interpolation gives peak absolute relative density and temperature
differences of 8.55e-4 and 2.66e-4. Quadratic interpolation through the
same two endpoints plus step 203 gives signed peaks of −8.06e-5 and
−1.89e-5. Using step 206 instead gives +6.40e-5 and +7.85e-6. This
sensitivity check cannot separate spatial differences from temporal
errors. Compare against the native 209-zone control at its exact stop.

## Where does the extra collapse time accumulate?

    python3 -B core_inflow.py "$FRESH100" "$NZ100" "$RUN108" > core_inflow.csv

The fresh step 175 and archived step 225 use their respective 100-zone
checkpoints. Compare each to both Run 108 checkpoints bracketing the first
crossing of that central density. No time interpolation is applied.
All radii are in solar units. Check the origin and shell mass integral
before using the stored faces. The mass inside each requested aperture
uses uniform density within each finite volume. For flow rates use the
two adjacent nonzero faces independently. They generally have different
radii across grids and give samples, not bounds on unresolved structure.

The compression column is −3u/r at the first face, the central limit
for regular homologous flow. The inner and outer rate columns give
the same kinematic quantity at each sampled face, which need not equal
the local velocity divergence away from the centre. The inward flow
is −4πr²uρ_face using the graded density reconstruction in gravity.py
at the endpoint. Divide by the enclosed gas mass at that same face
for the fractional growth rate. This estimates instantaneous transport
on a fixed grid. It does not reconstruct the time-integrated stage flux.

At 0.0150568 g/cm³ the fresh first face is at 0.0003 solar radii
versus 0.005792 in Run 108. Despite this difference, the compression
contrast persists far beyond these first faces. At 0.1 solar radii
the enclosed gas masses agree within 5%. Fractional growth near
that radius is 5.41–5.45e-6 per second versus 3.93–3.97e-5. Near
0.5 solar radii it is 3.57–4.12e-6 versus 2.64–2.78e-5. Near 10
solar radii the samples overlap at roughly 9e-7 per second. The
slower contraction extends over the core. These snapshots cannot
determine whether the difference originates at the centre, at the
shock or in the initial cloud. The earlier archived step at 0.00211
g/cm³ already has a smaller first-face rate than both reference
endpoints, 1.64e-5 versus 2.13–2.17e-5 per second.

The Explorer profile enclosed_growth_est uses Float32 log radii and
densities to integrate enclosed gas mass from zero. It uses the same
face flow estimate as the shell density panel. An uncertain velocity
sign leaves the face blank. From the project root run

    node test/explorer_gravity_math.cjs explorer/index.html "$RUN108/export" "$d/core_inflow.csv"

Across 72 face samples from checkpoints 601, 602, 636 and 637 the largest
relative difference was 1.56e-6. The 1e-4 regression threshold allows
0.01% error from profile rounding in this fixture only. It is not a
solver tolerance. The step export and hover browser tests used completed
Run 113. Exclude steps 39, 40 and 42 in Run 112 from timings because
the browser validation briefly used that worker slot.

## Core pressure and momentum at the inflow comparison

Use a clean project at 82ab0736 with the verified molecular inputs
and the same single-thread environment as the isotope replay. Here
FRESH100 needs the first 200 step rows and checkpoints 175 and 200.
The SHA256 of checkpoint 200 is
3af4df0b0d7be7194eaa5a5147b0a724ffe78d1088d1ec2445bfcbe37551eed9.
Run the following from the integration repository with d set to this
directory and OUT an empty directory.

    julia --startup-file=no --gcthreads=1 --project="$SOLVER" "$d/core_pressure.jl" "$LIT" \
        "$FRESH100/ck/ck_0000175.h5" "$NZ100/ck/ck_0000225.h5" \
        "$RUN108"/ck/ck_000000{601,602,636,637}.h5 > "$OUT/profiles.csv"
    PYTHONPATH=scripts python3 -B "$d/core_support.py" "$OUT/profiles.csv" "$FRESH100" "$NZ100" "$RUN108" > "$OUT/core_support.csv"
    cmp "$OUT/core_support.csv" "$d/core_support.csv"

The EOS calculation uses build_old_stage with each recorded composition,
radiation field and configuration. It checks the H₂ table digest. The
gas and turbulent pressure jump times face area divided by half the
sum of the adjacent shell masses gives outward acceleration. All 832
interior pressure accelerations agree with Run 108 after Float32 rounding.
Use Newtonian gas self-gravity GM/r² for both grids as a common reference.
Support is pressure acceleration divided by that positive magnitude.
Turbulent share uses the same denominator and retains its sign.

At each fixed interior face d(Mu)/dt contains momentum transport.
Subtract u dM/dt before dividing by the dual mass M to recover the
transport contribution to du/dt. Compare Run 108's harmonic slope
against the kinetic energy limiter from 82ab0736 on the same states.
The 40 Run 108 harmonic momentum terms before mass correction reproduce
the recorded advection at Float32 precision. All sampled faces have
inward flow. Both subtotal columns add the corresponding corrected
transport to pressure minus gas self-gravity. They exclude viscosity,
radiation force, halo gravity and relativistic corrections. The results
are instantaneous partial balances in cm/s², not native stage residuals.

At the faces bracketing 0.1 solar radii the fresh 100-zone step 175 has
support 1.0094–1.0096, smaller than 1.0207–1.0228 in Run 108 steps
636–637. The absolute turbulent contribution is below 2e-7 of gas
gravity there. Although pressure exceeds gravity in both calculations,
the inward transport contribution is much larger in Run 108. Both
reconstructions give outward subtotals of 0.207–0.278 for step 175
and inward subtotals of magnitude 0.557–0.671 in Run 108. They also
agree on the opposite signs near 0.5 solar radii.

The independent final column uses the change in stored velocity at
the same radius divided by the sum of accepted durations to the next
checkpoint. Near 0.1 solar radii the fresh run gives +0.039 to +0.052
over 183757 s (25 steps), and Run 108 gives −0.587 and −0.629 over
1279 s (one step from 636). The earlier archived step 225 illustrates
the limitation of the long interval. Its instantaneous subtotal is
negative but the mean through step 250 is positive. These tests locate
a change in flow, without establishing whether it is physical or which
upstream policy caused it. Exclude Run 112 steps 48 and 49 from wall
comparisons due to the two EOS audit slots.

## Replacement launch through 0.40 solar masses

    python3 -B fresh_accretion.py "$FRESH100" "$RUN110" > fresh_accretion.csv

This comparison checks the SHA256 of the header and first 488 steps
before selecting the surface mass crossings defined above. The extended
live_cost.csv uses the same launch for collapse. Step 450 records four
chunks and dterr_rtol 0.02. Runs 108 and 110 use one and 0.0003125.
In the 1e-8 to 1e-3 g/cm³ interval the mean physical step ratio is
5.70 and the inverse wall cost ratio is 9.87. Their product gives
56.2 times as many simulated seconds per wall second. The same ratios
for 0.01 to 0.30 solar masses are 22.0, 19.5 and 429. This includes
the effects of different versions and clouds. At the upper mass
crossing central temperatures differ by over 35000 K. Reproducing
speed alone would be insufficient evidence of convergence.

The 0.01 to 0.38 solar mass window ends at 0.380215 and 0.380098
solar masses. The replacement launch advances 5.982 years in 233 steps
and 1126 wall seconds. Run 110 advances 5.530 years in 5047 steps and
430559 wall seconds. Mean physical steps are 23.4 times larger and
mean wall cost per accepted step is 17.6 times lower, giving 414 times
the throughput. At 0.40 the throughput ratio is 418 but the replacement
overshoots the mass threshold by 0.0157 solar masses. These ratios
compare complete configurations. Both use a Newton tolerance of 1e-6.
The timestep error tolerance differs by a factor of 64.

For the active cloud pilots, call live_cost.windows(root, nz, [2e-18,
3e-18]) with nz=100 for the replacement and 209 for Runs 112 and 114.
Steps 28–38 of nz100 average 9.91e10 physical seconds and 3.00 wall
seconds. Steps 166–169 of Runs 112 and 114 average 6.90e11 physical
seconds and 19.85 and 19.35 wall seconds respectively. The upper
crossings occur at 0.858 versus 3.410 initial free-fall times and 304
versus 113 K. The short samples and different starting clouds limit
this comparison to observed costs.

## Fixed-face tests of pressure support

Using the same profiles.csv and six checkpoints as core_support.py, run

    for tool in core_stencil core_gradient; do
        PYTHONPATH=scripts python3 -B "$d/$tool.py" "$OUT/profiles.csv" "$FRESH100" "$NZ100" "$RUN108" > "$OUT/$tool.csv"
        cmp "$OUT/$tool.csv" "$d/$tool.csv"
    done

Group consecutive shells at fixed shared faces using volume means of
density and total gas plus turbulent pressure. Preserve face mass and
velocity. This tests the instantaneous stencil only. It does not remap
energy or evolve a coarser model. The response columns give numerical
over exact force for a uniform sphere with quadratic pressure and
linear inflow. At Run 108 step 636 face 26, grouping four shells
changes pressure support from 1.0207 to 0.9807 in units of self-gravity.
The harmonic momentum subtotal including gravity shifts from −0.0230
to −0.0673. The fresh step 175 face 18 gives +0.00847. This change
of stencil alone moves the subtotal in the opposite direction from
the observed difference. Accumulated grid effects remain possible.

For the native pressure jump write P = k ρ T q Z. Here q is an ideal
reference particle count per gram from nuclear and chemical abundances.
Z absorbs all departures from that reference including EOS effects.
Multiply each logarithmic jump by the logarithmic mean of P and split
the log q jump using the same identity for q. Add turbulent support
separately. The terms sum to the native pressure force. The 1e-10
relative check allows roundoff from differencing close pressures in
different orders. At these two faces density contributes 0.7759 versus
0.7684 and temperature 0.2087 versus 0.2050. The explicit H2 particle
term differs by less than 0.0002. This decomposition cannot separate
the indirect effects of chemistry on temperature or density.

## Resolving the molecular transition

Run from the integration checkout with d pointing to this directory.
Use the replacement nz100 launch identified by fresh_accretion.py.

    PYTHONPATH=scripts python3 -B "$d/molecular_clock.py" "$FRESH100" "$RUN108" > molecular_clock.csv
    PYTHONPATH=scripts python3 -B -m unittest discover -s "$d" -p 'test_*.py'

x is the central fraction of H nuclei bound in H2. Start at the first
density of at least 1e-8 g/cm³ to select depletion after formation.
For each descending threshold report the first sampled crossing.
The lower and upper durations respectively omit and include both
straddling steps. These are sampling brackets assuming no missed
recrossings, not bounds on integration error. The linear estimate
assumes x linear in time within each crossing step. Count whole steps
and wall cost after the lower-time crossing step through the final
crossing step. The maximum change includes the initial crossing step.
Run 108 uses Float32 exported fractions. The other run uses CSV values.

From x=0.5 to 0.2 the fresh run takes four whole steps versus 27,
with maximum changes 0.0723 versus 0.0130. The linear estimates differ
by 14%, yet the 213–366 ks and 277–300 ks brackets overlap. Even
at x=0.1 the density brackets overlap. The loose trajectory needs
an independent timestep refinement before using this clock.

Run 108 steps 343–590 cover the first central density crossings
from 1e-12 to 1e-3 g/cm³. Recomputing each accepted maximum from
before, stage and endpoint values with the logged weight and offset
matches the controller and solver logs within 1e-9 relative (allowing
roundoff in differences of logarithms). Density controls 234 steps,
H2 nine and temperature five. This audits the winning terms only.
Chemistry can affect density through pressure and cooling.

### Controlled replay protocol

Use the grid trial solver df80c158876a93648dc8861e3cf27f1845631fbe
with its Julia environment and the integration driver in this checkout.

    JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 \
        julia --startup-file=no --gcthreads=1 --project="$SOLVER" --compiled-modules=existing \
        "$d/molecular_replay.jl" "$LIT" "$RUN108" "$OUT"

OUT must be absent. Start each trial independently from the same
step 555 checkpoint and controller history. Retain all physics and
vary only dterr_rtol from 0.0003125 through 0.00125, 0.005 and 0.02.
Exclude the separate warmup and final restart verification from cost.
The common target is the last whole second before step 590, roughly
329511 s after step 555. Reject different clocks, non-TR-BDF2 steps,
failed H2 closure or inexact restart. Compare endpoint profiles and
energy budgets before interpreting throughput. These are experimental
branches and provide no independent spatial convergence evidence.

### Checking cost and physical endpoints together

    PYTHONPATH=scripts python3 -B "$d/replay_budget.py" accretion "$RUN110" "$ACCRETION" > accretion_budget.csv
    PYTHONPATH=scripts python3 -B "$d/replay_budget.py" depletion "$RUN108" "$OUT" > depletion_budget.csv

ACCRETION contains the [screened accretion trials](../README.md)
opaque and loose from step 5200. The second command requires all four
completed molecular replays above. No accretion data enter the depletion
comparison. The report verifies both input digests, accepted two-word
clocks, final recorded restart ledger, H₂ closure and endpoint grid.
It checks the serialized input settings against each output and requires
all other serialized settings to agree between outputs. The Julia driver
checks exact restart state equality. Use the same solver and table
manifest within a comparison. The Python check cannot verify the running
binary from the ledger alone.

Wall time includes compilation inside advance_step! and retries.
It excludes the warmup directory, checkpoint writes and restart checks.
Retried wall time includes the successful attempt. Allocations count
cumulative decimal GB, including temporary storage, not peak memory.
Imbalance is the summed signed energy residual in erg. Unsigned sums
its magnitude separately per step. Escaped and held refer to H₂ lines.
For each field the reported values are at its largest absolute endpoint
difference, with the outer face radius for a shell and the face radius
for velocity or flux. Relative sup divides by the field-wide maximum
absolute control value. Units are cgs except radius in solar units and
dimensionless abundances. F_2 is the 0.7551–11.2 eV continuum flux.

On the shared 217.84-day accretion interval, raising dterr_rtol from
0.0003125 to 0.00125 cuts steps by 48.2%, cumulative allocations by
36.4% and wall time by 39.7%. Allocations per step rise from 0.818 to
1.004 GB. Garbage collection takes 0.180% and 0.197% of elapsed time.
This does not measure the cost of creating or filling arrays. Steps
with retries consume 19.3% and 27.8% of wall time respectively.
Total H₂ escape differs by only 3.19e-7 fractionally, while the optical
flux at 50.487 solar radii falls from 8.667e9 to 8.301e9 erg cm⁻² s⁻¹
at the same endpoint. See the [local pulse analysis](../README.md#local-gas-response-during-the-pulse)
for the time history. This interval alone cannot select a global tolerance.

## Contraction at fixed enclosed gas mass

    h5diff "$FRESH100/ck/ck_0000000.h5" "$NZ100/ck/ck_0000000.h5"
    python3 -B core_contraction.py "$FRESH100" "$RUN108" "$RUN110" > core_contraction.csv

Use the same launch as fresh_accretion.py with checkpoints 175, 200 and
225. The archived and fresh 100-zone initial checkpoints compare equal
with h5diff. File hashes differ. The first printed timestep difference
is step 8. Equal initial data alone do not establish identical solvers.

The additional 0.015 to 0.05 g/cm³ row in dissociation_modes.csv spans
two preceding rows. Exclude it when summing disjoint intervals. Across
that interval the fresh and archived 100-zone histories take 729458.7
and 676082.8 simulated seconds by interpolation, versus 30690.0 for
Run 108. Even the shortest sampled 100-zone bracket exceeds the longest
209-zone bracket by a factor of 20. Within that interval the time spent
below 0.02 on first passage changes from 53341 s in the archive to
323485 s in the fresh run. Refinement should measure both passages.
The archive has no backward Euler steps here.

Set the local clock to zero at the first crossing of the fresh step 175
central density (0.0150568 g/cm³), interpolating in log density. The
age rows retain both neighboring checkpoints at equal elapsed time.
Density rows instead bracket the first crossing of each anchor density.
The duplicate first brackets are intentional. At the verified step 681
fork follow Run 110. Use uniform density and temperature per cell to
invert enclosed mass and mass-average temperature in each band.
Boundary cells can contribute to adjacent bands. The cells column counts overlaps.
These are snapshots of enclosed gas mass, independent of surface labels.

At 0.001 solar masses the fresh radius falls from 0.586 to 0.554 solar
radii over 183757 s. The 209-zone radius falls from 0.559–0.569 to
0.282–0.283. At that time the band from 0.0001 to 0.001 solar masses
averages 25963 K versus 45413–45535 K. At matched central density
instead, the 209-zone radius is still 0.533–0.541 and the band averages
23254–23591 K. The temperature ordering reverses. At the outer band
from 0.002 to 0.004 solar masses the temperatures already differ at
time zero (9293 versus 4832–4912 K). The contrast extends beyond the
first cell. The coarse inner band overlaps only four cells. Resolving
this requires controlled spatial and temporal refinement starting before
the initial profile difference, with identical physics and cloud inputs.

### Isolating timestep sensitivity during contraction

Run the controlled replay protocol with the same solver, environment and
verified tables as for depletion. Supply a new empty output location
(the directory must not yet exist). The contraction phase starts from
the archived step 590, independently of any depletion trial.

    julia --startup-file=no --gcthreads=1 --project="$SOLVER" --compiled-modules=existing \
        "$d/molecular_replay.jl" "$LIT" "$RUN108" "$OUT" contraction
    PYTHONPATH=scripts python3 -B "$d/replay_budget.py" contraction "$RUN108" "$OUT" > contraction_budget.csv

Use the last whole second before the step 673 reference crossing,
136594465318626 s. This advances 133665.61 s from step 590. The reference
central density rises from 0.00105729 to 0.05073766 g/cm³. Compare
native 0.0003125 with 0.000078125 for refinement and 0.02 to test the
other driver's tolerance at fixed resolution. The tight trial tests
whether the native result is stable under a further factor of four.
The loose setting is 64 times the native one. The warmup ends about
40 s after the parent checkpoint and is excluded. Any failed step,
backward Euler substitution or restart discrepancy stops this comparison.
Do not assume that the trials reach the same density at the target time.

The core columns measure radius at 0.001 solar masses and the mean
temperature and overlapping cell count between 0.0001 and 0.001 solar
masses using the same volume and mass conventions as core_contraction.
At the original step 673 those values are 0.368335 solar radii, 33149.5 K
and 15 cells. The separate late accretion pair above gives a temperature
difference of 0.0452 K near 101591 K and a radius difference of
4.13e-8 solar radii. Those late endpoints cannot bound the early error.

## Grid cost and momentum balance through 3.75 initial free-fall times

    PYTHONPATH=scripts python3 -B "$d/grid_windows.py" "$d/grid_samples" "$RUN112" "$RUN114" "$RUN113" > grid_windows.csv

Inputs are the original 209-zone grid, the smoothed 209-zone transition,
and the 233-zone refinement, in that order. The observer excerpts contain
all measurements from steps 101–133, 176–189 and 195–205 inclusive. These
windows start after crossing 1, 3.5 and 3.71 initial central gas free-fall
times. They avoid startup compilation and known pauses, including Run 112
steps 159 and 161 and Run 113 steps 192–194. Do not infer total elapsed
cost from these disjoint windows. The script checks observer provenance
and solver rows, compensated step clocks, both H₂ stages per step and
the Explorer endpoint against the central checkpoint. Bytes per step
include temporary allocations. Process peak RSS includes compilation.

Through the end of step 205 all three clocks reach 134938237027785.12 s
with zero low part. Central densities agree within 2.2e−9 relative and
temperatures within 5.0e−7 K. The radius-weighted momentum budget uses
all interior faces with both neighboring zones inside the first outward
crossing of half the central density. Sum each signed momentum rate per
mass weighted by dual mass times radius, then divide by the magnitude
of the corresponding gravity moment. At step 205 gas and turbulent
pressure supply 0.99558, advection −0.01416 and viscosity −0.00234.
The net is −0.02092 including gravity and radiation. These ratios are
instantaneous and the selected mass changes over time. They do not
measure velocity acceleration or imply hydrostatic equilibrium.

Steps 195–205 require 86 Newton iterations and 33 H₂ transfers on
each grid. The 209-zone grids use 182 and 176 wall seconds versus
223 on the 233-zone grid. Mean allocations are 407, 393 and 457 MB
per step. Garbage collection takes below 0.24% of wall time in this
window. Peak RSS ranges from 7.33 to 7.36 GB. Simultaneous jobs and
machine load affect timings. Agreement at this early epoch provides
no evidence of convergence during protostar formation.

## Replaying the fixed-face velocity diagnostic

The two Run 112 checkpoints used here were created before the new fields.
Use a disposable checkout of df80c158876a93648dc8861e3cf27f1845631fbe
with its Julia environment. Its src tree matches the recorded 07e74215
source. The patch below adds only the velocity diagnostics from feaccd54.
Use absolute paths for SOLVER, RUN112, LIT and OUT. Run these commands
from the integration checkout with d set to this directory.

    git -C "$SOLVER" apply - < "$d/velocity_export.patch"
    JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 \
      julia --startup-file=no --gcthreads=1 --project="$SOLVER" --compiled-modules=existing -O1 \
      "$SOLVER/scripts/export_checkpoints.jl" "$RUN112" "$OUT/export" --h2-tables "$LIT" --steps 189,205
    PYTHONPATH=scripts python3 -B "$d/velocity_export.py" "$RUN112" "$OUT" > "$OUT/check.csv"
    cmp "$d/velocity_export.csv" "$OUT/check.csv"
    node test/explorer_velocity.cjs "$OUT/export" "$OUT/check.csv"

OUT must exist and export must be new. The browser check needs Playwright
and Chromium. The earlier attempt using feaccd54 itself at -O1 rejected
both frames on exact H₂ population comparison. The original solver with
the diagnostic patch at -O1 reproduced both population arrays exactly.
This does not identify the individual source change behind the mismatch.
Preserve the original solver for older checkpoints.

All 133 original Float32 fields match in both frames. Reconstruct the
dual mass correction independently from saved radii, velocities and
densities using the recorded inflow boundary. Of the 416 interior samples,
all agree at Float32 precision. Momentum divided by mass and velocity
rate have opposite signs at zone 56 of step 189 and zones 27, 40, 44 and
49 of step 205. These small instantaneous rates do not establish a
resolved flow reversal. The mobile browser check at 375 by 812 pixels
probes a sign difference in each frame, compares every interior CSV
sample, checks the surface gap and switches to a legacy layout.

Run 112 used the CPU slot for these checks while resuming after step
205. Exclude step 206 of both Run 112 and Run 114 from steady timing
comparisons because both workers also compiled on restart.

## Exact H₂ replay versus the size of a numerical difference

Use the unpatched grid solver df80c158 as SOLVER and integration
5e7c24e6 as the comparison source. Run the diagnostic from this
integration checkout using Julia 1.12.6, the same table root and one
thread for Julia, OpenBLAS and Accelerate. Create a separate private,
empty OUT directory for each case. Only deserialize files created by
the reference command in that directory. The intermediate Julia
serialization is temporary and is never used to resume a calculation.

    export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
    julia --startup-file=no --gcthreads=1 --compiled-modules=existing -O1 --project="$SOLVER" \
      "$d/line_replay.jl" reference "$LIT" "$RUN112" "$OUT" 189 205 > "$OUT/reference.csv"
    julia --startup-file=no --gcthreads=1 --compiled-modules=existing -O1 --project=. \
      "$d/line_replay.jl" compare "$LIT" "$RUN112" "$OUT" 189 205 > "$OUT/compare.csv" 2> "$OUT/compare.log"
    PYTHONPATH=scripts python3 -B "$d/line_replay.py" "$RUN112" "$OUT" 189 205 > line_cloud.csv

Original denotes the grid solver. Current denotes the integration
solver. Original_continuum uses the integration solver with the grid
solver's per-line continuum extinction and emissivity held fixed.
The three comparisons use the identical gas profiles and colliders,
cold population starts, the configured screening choice and the same
ALI tolerance. Each population error compares directly to the saved
checkpoint. Max_rel divides by the larger of the two magnitudes and
max_ulps counts intervening Float64 spacings. Level and zone identify
the largest absolute difference. Indices are immaterial for zero error.

Scale is the integral of absolute net line power before continuum
return, in erg/s, on the grid solver. Gas_l1 and absorption_l1 integrate
absolute changes in line power and continuum return separately using
shell volumes, then divide by that scale. Their sum bounds the change
in net gas loss from these two terms. Escape_signed is the signed
outer luminosity change on the same scale. Closure measures the
volume-integrated absolute discrepancy between loss after continuum
return and luminosity divergence. Frozen_equal checks numerical
equality of populations, both loss arrays and all face luminosities
against the grid solver. The input equality flags compare the same
two revisions before freezing and are repeated on all rows of a step.

At steps 189 and 205 the grid solver exactly recovers all 13167 saved
populations. With current inputs the peak absolute fraction change is
4.82e−35 or less, with at most eight Float64 spacings anywhere. Gas_l1,
absorption_l1 and escape_signed are zero. Supplying the grid solver's
continuum to the current line solver restores exact equality. This
isolates the path through the continuum inputs without identifying a
single responsible operation. Keep exact replay checks in production.

For line_dense.csv use a new OUT and replace RUN112 with RUN108 and
189 205 with 555 590 636 673 in all three commands. Keep the same two
solver revisions. The grid solver is an independent reference for Run
108, which recorded revision 682e39d6. It recovers all 52668 saved
populations exactly. These four checkpoints sample dissociation through
contraction, with central temperatures from 4497 to 40558 K.

At full precision the current calculation differs in 82–123 entries
per checkpoint by at most six Float64 spacings. The largest absolute
difference is 1.324e−23 in the fraction at level index 11 in shell 183
at step 636. With the original continuum there are still 70–104
differences per checkpoint. Thus a change within transfer also affects
dense replay. The maximum sum of gas_l1 and absorption_l1 is 5.35e−17
at step 590. No outer luminosity change is resolved at any of the four
steps. These global measures do not bound fractional differences in
shells with nearly zero net loss. The test holds the state fixed and
does not constrain amplification in an evolved trajectory. Do not use
it to relax a restart check or to infer that all source revisions agree.

Run 112 lent its CPU slot for the two sequential comparisons while
resuming its own trajectory. Keep its restart step 206 out of steady
wall-time benchmarks. Run 114 continued independently.
