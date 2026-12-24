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

Run 107 lent its CPU slot for extraction during step 1187.
