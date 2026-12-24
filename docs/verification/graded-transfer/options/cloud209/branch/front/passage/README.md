# H₂ depletion across two common radial bands

How much work is needed to move the molecular transition through
the same radial range? Runs 107 and 110 have different collapse
times and different solver builds. Compare elapsed times between
events. Neither solution is an accuracy reference.

[Profiles](samples.csv) cover Run 107 steps 680–750 (137 shells,
c345dfc6) and Run 110 steps 719–872 (209 shells, f441d875).
Their identical radial boundaries are 0.758151, 0.862703 and
0.981672 R☉. The two volumes are shells 30 and 31 on Run 107,
and pairs 59–60 and 61–62 on Run 110. The x30 and x31 columns
weight the H₂ fraction by ρ V (Yp + 2 Yd) following Titan's
hydrogen inventory convention. The weighting uses the high word
of density. Mass in g is enclosed by the fixed outer boundary.
Radii r0 through r2 are in cm. Shock is the reported pre-shock
radius in R☉. The one-based face index includes the origin.

## Passage times and work

[Timing brackets](passage.csv) use the two accepted outputs enclosing
each unique downward crossing. Interpolate each crossing linearly
in time. Subtract the latest possible first event from the earliest
possible second event for the lower bound, and vice versa for the
upper bound. These bounds describe output sampling alone.

| H₂ fraction | Run 107 elapsed s [bracket] | Run 110 elapsed s [bracket] | Steps 107 → 110 | Transfers 107 → 110 |
|---|---:|---:|---:|---:|
| 0.100 | 15,139 [14,757–15,890] | 14,095 [13,946–14,315] | 36 → 71 | 186 → 289 |
| 0.050 | 13,083 [12,658–13,444] | 12,906 [12,741–13,327] | 35 → 69 | 181 → 281 |
| 0.025 | 11,995 [11,904–12,407] | 12,468 [12,347–12,698] | 36 → 68 | 186 → 272 |

The 0.10 brackets are disjoint. The two lower fractions have
overlapping brackets. The inferred grid difference changes sign
as the bands empty. These measurements track changing abundances
in fixed volumes, including transport, mixing and reactions.
They do not measure a material speed or isolate numerical diffusion.

Count complete accepted steps after the first crossing output
through the second crossing output. At 0.05 the finer calculation
uses 765 Newton iterations against 381, while transfers rise by
55%. In Run 110 H₂ sets the largest accepted curvature estimate
on 57 of 69 steps accounting for 82.7% of 4,916.5 worker seconds.
This attributes the **step** to its controlling variable. It does
not imply that the line solver took 82.7% of the CPU time. On both
grids every H₂ peak in these windows lies in a shell touching the
reported shock face. Windows overlap and must not be summed.
Run 107 includes worker pauses, so its wall times are unsuitable
for a speed comparison.

Over the same whole steps at 0.05, mass inside 0.981672 R☉ rises
by 2.70e29 g and 2.88e29 g respectively. Dividing by the sum of
accepted durations gives 0.332 and 0.351 M☉/yr. These are fixed-volume
mass growth rates. The moving stellar surface can report a different
accretion rate.

## Larger adaptive steps on the 209-shell grid

Starting from Run 110 checkpoint 710, change only the curvature
tolerance from 0.0003125 to 0.00125, as in the
[earlier test on 137 shells](../../../../../../collapse-clock/front/paired/README.md#independent-check-on-137-shells).
The factor of four tests a nominal doubling of step size on a
smooth quadratic path. Keep the original first proposal, nonlinear
solve, radiation closure and rejection rules. This offline trial
does not change the running calculation.

Both paths advanced **30,990.509628 s**. The control reuses the
[archived steps](replay/prefix.csv) through 839, reproduces step 840
exactly and stops at a scheduled output between steps 840 and 841.
The [trial](replay/steps.csv) lands on the same two-part clock.

| [Work and energy](replay/summary.csv) | Control | Larger steps |
|---|---:|---:|
| Accepted steps | 131 | 69 |
| Rejected error estimates | 1 | 6 |
| Newton iterations on accepted attempts | 1,435 | 755 |
| GMRES iterations across attempts | 7,014 | 4,018 |
| H₂ transfers across attempts | 530 | 307 |
| Signed imbalance / H₂ escape | 5.64e−5 | 3.17e−5 |
| Sum of absolute imbalances / H₂ escape | 6.00e−5 | 3.43e−5 |
| Sum of absolute held–escaped differences / H₂ escape | 2.60e−12 | 7.89e−12 |

The original [worker](replay/worker.csv) used four transfers on
step 840. Replaying it with a fresh cache required five. The table
counts the replay. For timing, use the worker through 840 and the
scheduled final step to exclude the restart compilation cost. This
gives 9,132.97 s versus 5,205.54 s, a 43% reduction in measured
solver time. Cumulative allocation was 114.46 versus 63.37 GB
([trial counters](replay/detail.csv)). The jobs ran at different
times on a shared laptop. Counts give stronger evidence than timing.

| [Passage](replay/crossings.csv) | Control s | Larger steps s |
|---|---:|---:|
| Sonic transition | 12,127.6 | 12,129.7 |
| H₂ = 0.100 | 14,094.8 | 14,097.4 |
| H₂ = 0.050 | 12,905.5 | 12,905.0 |
| H₂ = 0.025 | 12,467.8 | 12,472.6 |

The [sonic marker](replay/markers.csv) crosses zero as inward speed
falls below the smaller adjacent sound speed at each band's inner
face. The replay uses gas mass weights for H₂. The maximum absolute
difference from the hydrogen-weighted means above on overlapping
archived samples is below 4e−15. All four passage brackets overlap.
The interpolated differences are unresolved at the sampled cadence.

The largest [endpoint differences](replay/differences.csv) are
0.0116% in density, 0.0159% in temperature, 204.2 cm/s in face
velocity and 3.30e−5 in H₂ fraction. Density and temperature are
trial/control minus one. Velocities and fractions are signed
trial minus control, except species which gives the largest absolute
chemical change per shell. This supports testing a longer continuation
with the larger tolerance. It does not test earlier collapse,
accumulated phase drift or nuclear evolution.

## Reproduce

Set `$J` and `$B` to the Run 107 and 110 archives, respectively.
Use Python 3.11+ with h5dump and a fresh path `$result`. Each sample
includes its checkpoint SHA-256. The reader checks the solver clock,
accepted peak, fixed mesh and diagnostic shock position.

```sh
p=docs/verification/graded-transfer/options/cloud209/branch/front/passage
python3 -B scripts/graded_depletion.py "$J" "$B" "$result"
cmp "$result/samples.csv" "$p/samples.csv"
cmp "$result/passage.csv" "$p/passage.csv"
python3 -B -m unittest test.test_graded_passage
```

For the adaptive comparison use the pinned Run 110 project and
tables from the [front replay](../README.md). Choose a fresh output
path for `$replay`. Inputs are [hashed](replay/inputs.csv).

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
julia --startup-file=no --project="$qt" --compiled-modules=existing -t1 scripts/graded_line_interval.jl "$LIT" "$B" "$replay" 710 depletion 131
python3 -B scripts/graded_passage.py "$replay" "$B" --depletion
for file in inputs markers crossings prefix summary differences; do
    cmp "$replay/$file.csv" "$p/replay/$file.csv"
done
python3 -B scripts/allocation_windows.py "$B" "$p/replay/worker.csv" 711-840
```

Exclude Run 107 steps 1187–1188 from timing because that worker
lent its CPU slot to extraction and replay.
