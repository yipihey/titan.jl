# Retaining weak radiation equations in the Newton solve

The [directional audit](../README.md) found a large predicted change
in an equation removed by the active set. Experimental revision 1b85847
keeps radiation variables free until they reach the existing positivity
guard. The chemistry and nuclear masks, residual weights, physical
equations, line search and tolerances are unchanged from 5c626c1.
The following are independent one-step trials from a120310 checkpoints.

| Trial | Control GMRES | Trial GMRES | Trial duration / control duration | Trial mode |
|---|---:|---:|---:|---|
| 115 | 869 | 717 | 1 | TR-BDF2 |
| 148 | 889 | 160 | 32 | TR-BDF2 |
| 166 | 2547 | 277 | 4 | TR-BDF2 |
| 195 | 762 | 209 | 4 | TR-BDF2 |
| 200 | 120 | 104 | 2 | TR-BDF2 |

The [summaries](summary.csv) include compilation on the first trial.
Trial 166 avoided a backward Euler fallback. The [stage log](finish.csv)
still has three failed solves at 115. The 148 control includes a
Wien-tail derivative problem. With that derivative fixed independently
the [Rosseland replay](../../rosseland/replay/README.md) used 258
iterations and the same duration as the trial. There is no evidence
that the mask change alone accounts for the factor of 32.

## Equal elapsed time

The [trial file list](trials.sha256) uses the predecessor's step plus
one as the identifier. The [raw comparison](compare.csv) records both
clocks, which often differ. Only the following pairs were compared
field by field. Each starts with the same saved state and has matching
configuration, grid and final time. The last reference takes two steps
while the trial takes one.

| Trial | Reference | Max relative density change | Max relative T change | Max absolute xH₂ change |
|---|---|---:|---:|---:|
| [115](equal-115.csv) | control 115 | 1.59e−13 | 2.58e−11 | 3.11e−15 |
| [148](equal-148.csv) | Rosseland 148 | 1.30e−12 | 8.93e−12 | 2.81e−16 |
| [200](equal-200.csv) | control 201 | 1.07e−8 | 1.07e−8 | 9.14e−14 |

The Lyman–Werner energy difference divided by the **reference peak**
is 0.994, 0.992 and 1.101 respectively. Group 3 remains unresolved
even though the gas state agrees closely. In the forward H₂ destruction
term in PrimordialNet, the coefficient multiplying E₃ at fixed shielding
is bounded by 5697.05 in cgs units. This follows from the configured
11.2 to 13.58993546844375 eV band and shielding at most one. Multiplying
the largest absolute E₃ difference in each comparison gives upper bounds
of 5.22e−19, 1.36e−18 and 1.44e−18 s⁻¹ on the instantaneous rate change
per molecule from this term alone. These are endpoint checks. They
do not bound time-integrated errors, reverse reactions or the later
irradiated cloud.

Use the original single-threaded -O2 environment and fresh OUT. The
comparison helper takes the reference first and uses h5dump to read
double precision data. For trial 148 substitute the Rosseland trial
file for the first argument. It rejects unequal final times, including
control 200 against trial 200.

```sh
julia --project=. --startup-file=no scripts/trace_cloud.jl \
  "$TABLES" "$OUT" "$ORIGINAL" 166 195 200 148 115 --compare
python3 scripts/compare_cloud_states.py \
  "$ORIGINAL/ck/ck_000000201.h5" "$OUT/trial-200.h5"
```

The [weighting experiment](weights/README.md) measures the cost and sensitivity of resolving weaker radiation groups.

The [flux scale check](scale/README.md) compares the measured Newton
correction to the actual flux change on the same five proposals.
