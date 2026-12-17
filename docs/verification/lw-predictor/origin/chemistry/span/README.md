# When LW sets the cost of early collapse

This [moving cloud](../README.md) starts from the blue z = 19 profile
in Run 63, with 100 shells from the origin, the fixed dark matter halo,
and a prescribed outer speed. The two calculations carry their own
checked states from 21,745 years to 100,000 Julian years, exactly
3,155,760,000,000 s. Both evolve two radiation moments with stationary
angular factors, finite chemistry including H⁻ and H₂⁺ and separate H₂
line transport. Gas energy includes the H₂ line power once. It is absent
from the IR group. The component calculation omits convection and
turbulence. Neither run represents the requested stellar lineage.

[Endpoint summary](results/summary.csv) · [Timesteps](results/history.csv) ·
[Shells](results/shells.csv) · [Radial differences](results/differences.csv) ·
[Charge sources](results/sources.csv) · [Forces and energy](results/balances.csv) ·
[LW propagation](results/transport.csv)

## Time refinement

The maximum log change per step was limited to 0.01 (C10) or
0.005 (C5) as in the earlier study. The electron fraction determined
the largest measured change on every step in both runs. There were
no retries. The guard was used by at least one shell in 349 of 350
C10 line passes and 695 of 696 C5 passes. The forward LW destruction
integrated in any shell was below 2.55 × 10⁻¹² of the H inventory.
Net atomic H recombination supplied 99.85% of the central electron loss.

| Quantity | C10 | C5 |
| --- | ---: | ---: |
| Accepted steps | 175 | 348 |
| Full corrections over all line passes | 2,164 | 3,814 |
| Central electrons per H nucleus | 2.965471 × 10⁻⁵ | 2.958333 × 10⁻⁵ |
| Central H nuclei in H₂, fraction | 0.001081603 | 0.001081625 |
| Central temperature (K) | 173.90932 | 173.90887 |
| Escaped H₂ energy (erg) | 2.442102 × 10⁴⁵ | 2.442044 × 10⁴⁵ |
| Maximum normalized energy imbalance | 9.48 × 10⁻¹⁴ or less | 1.69 × 10⁻¹³ or less |
| Summed signed imbalance (erg) | −1.49 × 10³⁶ | −3.03 × 10³⁵ |

The coarser central electron fraction is 0.241% higher. The two
recombination estimates differ by 0.246 percentage points. No
extrapolation enters the solution. The maximum H₂ fraction difference
is 4.01 × 10⁻⁸ or less and the temperature difference below 0.000756 K,
both in shell 80. The LW energy density differs by 0.344% of the C5
peak. This exceeds the measured impact of the predictor by orders of
magnitude. For these data the timestep deserves greater attention than
further tightening the LW predictor.

The normalized imbalance uses the starting thermal scale of each step.
The balance table restores that scale for the signed sum in erg.
It also reports surface mechanical work, viscous heating, radiation
storage and boundary transport. The C10 continuum surface integral
and storage change are approximately +5.59129812 × 10⁵² and
−5.59129806 × 10⁵² erg. These include the large bath contribution
as the domain contracts. The verifier checks local fluxes, face
work and group sources before summing the ledger. The two rounded
integrals cannot resolve the imbalance by subtraction.

The C10 continuation from 21,745 years took about 11 minutes, and C5
about 20 minutes, on a shared machine with one Julia thread each.
Sampled resident memory was around 1.8 GiB per process. These timings
include compilation. Cold replays of the last steps matched the full
step directories exactly.

## Why a weak band can dominate

Late in this interval the outer pressure and chemical tests can pass
long before the group 3 energy balance. For example at C10 step 156,
the first line pass took 25 full Newton corrections. By correction 3
the largest non-LW material or group error was 5.37 × 10⁻¹⁰ and the
normalized force error below 5 × 10⁻¹⁶. The LW row in shell 1 was
still at 1.52 × 10⁻⁴. The matrix holds the angular ratios fixed,
while the next residual updates them from the full angular solution.
The slow contraction is consistent with lagged angular feedback.
This observation alone cannot separate its contribution from noise
in small upwind fluxes or other omitted derivatives.

Keep the [guarded test](../../README.md) at 10⁻⁶ in this regime.
Keep all the other equations, the 10⁻⁸ exposure and thermal tests,
and the independent inventory checks. No age threshold is needed.

### A faster starting guess

The [experimental predictor](../../../../../../test/ion_lw_sweep.jl)
first solves to a provisional LW ceiling of 10⁻⁴, the square root of
the ordinary 10⁻⁸ residual goal. This tests a handoff half way to unity
in logarithmic residual. The physical vetoes still apply. Only in this
predictor, hold material coefficients, emission, and work fixed and
refresh the LW angular solution as the trial energy changes. For tied
outward fluxes the linearized energy problem at fixed angular factors
is lower triangular. Use a forward substitution. In each shell the
outgoing correction enters the next shell as an incoming power.

The procedure requires a dark exterior in LW. It returns to the joint
solver on optical depth above the configured thin limit, an inward
angular ratio or a nonpositive proposal. Stop when the provisional
residual reaches the ordinary guarded target or after 64 sweeps, the
existing moving solver iteration budget. Keep the best trial for the
joint solve. The cap limits predictor work only. Step 156 hit the cap
and the first full recomputation still had a residual of 1.10 × 10⁻⁶.
Two more joint corrections were necessary in that pass. No provisional
state can pass directly into H₂ transfer or a checkpoint. Every final
state undergoes the ordinary coupled residual and line iteration tests.
In a separate pulse with initial unshielded exposure 0.1 the predictor
performed zero cheap sweeps. All numerical tables matched the strict
solve with the same code revision byte for byte.

| [Isolated step](paired.csv) | Full corrections before | After | LW sweeps | Elapsed before (s) | After (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 148 | 16 | 6 | 11 | 5.94 | 3.55 |
| 156 | 27 | 9 | 64 | 8.50 | 4.33 |
| 165 | 27 | 7 | 21 | 8.38 | 3.88 |
| 170 | 22 | 7 | 16 | 7.29 | 3.86 |

Both paths start each comparison at the identical checkpoint with the
same duration. Step 100 compiled both paths and is excluded from timing.
Order alternates. The four pairs used 30.10 and 15.62 s and allocated
6.70 and 2.18 GB cumulatively, including diagnostic output. Timings are
single samples on a shared machine. The total allocation is distinct
from peak resident memory. All direct trials reproduced the original
eight tables. The largest H₂ fraction difference in the four pairs was
3.69 × 10⁻¹⁸. This is a sample selected for high cost.

The [fixed-duration replay](window.csv) starts once at the C10 step 147
checkpoint. The only subsequent input from that run is the duration of
each step through 175. Full corrections fell from 637 to 204, with 991
single-group sweeps. Across all 28 accepted endpoints and 100 shells the
largest H₂ fraction difference was 4.93 × 10⁻¹⁶ or less, temperature
4.27 × 10⁻⁸ K or less, and LW energy density 1.65 × 10⁻⁶ of the
instantaneous control peak or less. The largest relative difference
in emergent H₂ luminosity was 1.12 × 10⁻¹⁵ or less.

The [adaptive branch](adaptive/history.csv) reads the same step 147
checkpoint (75,362 years, rounded) and uses the original controller to
choose all subsequent durations. It records a new experiment contract
and checks that the entire serialized starting state is byte-identical.
There were 28 steps with no retries, 204 full corrections and 991
single-group sweeps. The durations now differ. At the exact endpoint
the [largest H₂ fraction difference](adaptive/differences.csv) was
3.70 × 10⁻¹⁶ or less, the largest temperature difference below 3.43 ×
10⁻⁸ K, and the LW difference below 5.97 × 10⁻⁷ of the control peak.
The integrated escaping H₂ energies over this interval were
6.04574401110820 × 10⁴⁴ and 6.04574401110827 × 10⁴⁴ erg.
These results support using the predictor in further cloud experiments.
The native Eulerian TRBDF2 solver uses different radiation equations.
A bright pulse at the initial time cannot validate illumination that
changes rapidly during an implicit step.

### Where can a residual travel?

For a separate linear diagnostic, fix gas, emissivity, work, opacity
and angular ratios on the recorded history. The [verifier](../../../../../../test/check_ion_cloud_span.py)
requires outward angular factors and the optically thin tie at every
interior LW face. Let V be the new shell volume, m Δv its swept volume,
D = c A h Δt the volume multiplying outgoing energy in the transport
term, and α the step's absorption divided by the local energy density.
At the outer boundary use its outgoing factor. With R the saved
integrated residual per volume, the correction satisfies

```text
[V (1 + α) + D] δE = (V − m Δv) δE_old + D_inner δE_inner − V R.
```

Initialize both the temporal history and the inner boundary contribution
to zero. Propagate only defects where LW used the guard and only on the
last pass at each accepted time. Also solve with magnitudes of those
defects and then with magnitudes of all LW residuals. The nonnegative
coefficients make the unsigned response an envelope for the signed
response in this frozen problem. The current and previous states on the
physical path remain unchanged. Weight the response in each shell by
the same unshielded conversion and duration or by the accepted shielded
forward loss per unit field. The transport table gives the signed and
unsigned changes in H₂ loss, accumulated unshielded exposure change,
the corresponding all-row exposure, accumulated absolute absorption
change in local thermal units, and the peak unsigned fractional field
response. C10's largest accumulated unshielded response was 4.08 × 10⁻¹²
or less. Its shielded effect on H₂ fraction was below 2.41 × 10⁻¹⁸.
Neither number bounds the nonlinear error when the radiation affects
the gas, angular factors, opacities or emission. In particular this
experiment does not test a stellar source turning on between samples.

## Pressure precision at the origin

[Grid comparison](center/summary.csv) · [First-face history](center/forces.csv) ·
[Common exterior shells](center/differences.csv)

Using the average of the adjacent shell masses μ and the time-averaged
area A, the pressure drop required by gravity alone is μg/A. Divide
that by the larger spacing of the two midpoint pressures to measure
how well it can be represented. Also compare the pressure acceleration
from the midpoint difference with the acceleration inferred from
the velocity change after removing gravity, stress and radiation.
The mismatch is signed and normalized by the magnitude of gravity.
It measures the discrete force residual on a physically interesting
scale. It can be large even when the solver passes its normalization
by the sum of the two gross pressure tractions.

Independently initialize grids ending the first sphere at original face
30 and 40. These are samples ten shells apart on the log grid.
The moving grid keeps its topology thereafter. Integrate the initial mass,
species numbers and gas internal energy over all merged volumes and
invert the same EOS. Initial radiation energies are uniform inside the
cut. Preserve each retained face velocity and flux, including the
origin. This procedure changes the central kinetic quadrature, which
the summary reports separately. In both cases the absolute change is
below 1.4 × 10⁻¹⁶ of the internal energy of the merged sphere. The new
gravitational binding energy quadrature still requires an independent check.

| Shells | First radius (cm) | Gravity in pressure spacings | Maximum absolute mismatch / gravity |
| --- | ---: | ---: | ---: |
| 100 | 2.087 × 10⁹ | 0.0108 | 370.12 |
| 71 | 3.747 × 10¹² | 34,869 | 1.49 × 10⁻⁴ |
| 61 | 4.963 × 10¹³ | 6,118,694 | 9.48 × 10⁻⁷ |

All three used C10 and reached the earlier 21,745-year endpoint in
60 steps. The maximum temperature difference in the common exterior
shells was below 9.34 × 10⁻¹⁰ K and the H₂ abundance difference below
5.27 × 10⁻¹⁷. The central temperatures differed by less than 1.16 × 10⁻⁷ K.
Integrated H₂ line escape changed by less than 1.2 × 10⁻¹⁴ in relative
terms. A central sphere with finite mass can resolve gravity in the
initial cloud far better than a tiny stellar-scale cell. This comparison
does not determine the correct central mass at protostar formation or
establish spatial convergence outside the projected region. Retain the
finer exterior grid and test the centre as the gas contracts.

## Reproduction

From the verification checkout, choose a fresh output directory and run

```sh
bash test/verify_ion_cloud_span.sh "$OUT"
```

This checks the original archived schedules first. It reconstructs
both continuous histories, including checkpoint hashes, accepted
controller decisions, the gross and net electron ledgers, the pressure
and force terms, line and group balances, both centre projections, the
paired predictions, the fixed-duration and adaptive branches, the bright
pulse comparison and both offline explorer pages. The hashes in
[archive.sha256](archive.sha256) identify the additional files.
The archive contains only the suffix steps for C10 and C5, along with
the full charge ledgers. The replay verifies earlier ledger rows byte
for byte. Use a filesystem supporting symbolic links.

To repeat the two cold restarts, recompute the charge sources and check
a cold branch restart too, use the following invocation instead, with
a repository containing solver commit 12000331 and the original H₂
and CIA tables. Use the [parent environment](../README.md).

```sh
bash test/verify_ion_cloud_span.sh "$OUT" "$SOLVER" "$TABLES"
```

To repeat the integrations in additional fresh paths under the verified
output, run the following serially in Bash. These are independent
experiments. Nothing is appended to a live calculation.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_CPU_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$OUT/solver")
args=("$OUT/parent/parent/base/initial" "$TABLES")
runs=$OUT/long-analysis
target=3.15576e12
"${j[@]}" test/ion_chemical_clock.jl "${args[@]}" "$OUT/long-new" 0.01 "$target" "$OUT/parent/c10/step-60/checkpoint"
"${j[@]}" test/ion_chemical_clock.jl "${args[@]}" "$OUT/fine-new" 0.005 "$target" "$OUT/parent/c5/step-119/checkpoint"
for k in 30 40; do
    "${j[@]}" test/ion_cloud_center.jl "${args[@]}" "$OUT/r$k" "$k" 0.01 6.862200687678322e11
done
"${j[@]}" test/ion_lw_sweep.jl "${args[@]}" "$runs/c10" "$OUT/paired" 100 148 156 165 170
"${j[@]}" test/ion_lw_window.jl "${args[@]}" "$runs/c10" "$OUT/window" 148 175
"${j[@]}" -e 'include("test/ion_origin_lw.jl"); a=origin_seed(ARGS[1],ARGS[2]); test_interval(a,ARGS[3],a.dt,0.;exposure=.1)' "${args[@]}" "$OUT/bright"
"${j[@]}" test/ion_lw_adaptive.jl "${args[@]}" "$runs/c10/step-147/checkpoint" "$OUT/adaptive" 148 "$target"
```

Early and extended replays are separate downloads. Open the generated
`chemistry.html` or `cloud-100k.html`, or start the server with
`bin/titan explore --cloud-chemistry`. The extended page uses cap 0.005 as the default
primary schedule. Comparisons away from common endpoints show the two
actual sample times. The pressure diagnostic is for the innermost
moving face of the 100-shell cloud.

```sh
python3 -B test/test_explorer_server.py
node test/ion_chemistry_view.cjs "file://$OUT/chemistry.html" "$OUT/parent/results"
node test/ion_chemistry_view.cjs "file://$OUT/cloud-100k.html" "$OUT/results"
```
