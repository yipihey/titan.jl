# Two initial epochs on 100 fixed shells

These experiments use **different initial clouds** from [Figure 2](../../../z19.md).
Time starts at zero in each. They are independent solver checks. The first
four steps of the z = 19 trial have been saved separately to allow for
direct comparisons as the trial grows. The red run stops at its step
budget. Neither experiment identifies a stellar endpoint.

## Reproduce

Use the pinned manifest and line tables from the [coupling check](../README.md).
The launcher here passed `--compiled-modules=existing -O2 -t1` to Julia 1.12.6
with one thread per math library. Use separate output directories and
the specified solver revision for each command.

```sh
D=runs/clouds
T=../popiii_lit
# 2aa2b42
bin/titan run eulerian --nz 100 --h2-tables "$T" --compatible-gravity-work --steps 32 --snap 1 --every 1 --out "$D/long-lines-100"
# fd44f5e, reproduce just the four-step prefix of the 32-step job
bin/titan run z19 --nz 100 --h2-tables "$T" --compatible-gravity-work --steps 4 --snap 1 --every 1 --out "$D/z19-first-four"
# Analysis from the checkout containing this report
for name in long-lines-100 z19-first-four; do
    julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/h2_interval.jl "$D/$name-audit" "$D/$name"
done
```

Each directory contains the saved science histories, solver counters,
[endpoint audit](../grid/README.md) and hashes of inputs and exports.
Wall times depend on simultaneous work and compilation. The checksum
list excludes solver.csv because it includes wall times. A run can be
checked from its directory with `shasum -a 256 -c /path/to/SHA256SUMS`.
The Titan configuration hashes match across epochs. The initial
checkpoint, boundary and command are required to identify a cloud.

## Measurements

| Quantity | [z = 19 prefix](z19-first-four/intervals.csv) | [Red, +9 Myr](long-lines-100/intervals.csv) |
|---|---:|---:|
| Time advanced (s) | 1.625e7 | 3.67112346e11 |
| Accepted steps | 4 | 32 |
| Newton retries | 0 | 1 |
| Initial escaping H₂ power (erg/s) | 5.30859e32 | 2.07492e33 |
| Integrated escaping H₂ energy (erg) | 8.62646e39 | 7.68331e44 |
| Change in gas internal energy (erg) | −1.33346e42 | −7.99663e46 |
| Change in group radiation energy (erg) | 3.52339e45 | 1.55504e50 |
| Signed imbalance divided by escaping H₂ energy | −0.5565% | +0.04594% |
| Sum of step times after step one (s) | 33.1 | 618.1 |

The red run used 6.31 GB peak RSS including compilation. At step 31 the
first Newton attempt failed. Titan accepted a shorter step and used
205 Krylov iterations across attempts. The central temperature moved
from 246.78 K to 281.01 K between steps 27 and 29 and back to 254.58 K
by step 32. Separate timestep and mesh tests are needed to distinguish
a physical oscillation from an initialization or resolution effect.
The controller accepted step 28 at 1.005 normalized curvature units
under the [existing limit of 1.2](../../../controller/README.md).

The background energy flowing through the outer face is significant.
For example, the advective term alone in the red run is
4π R² u a T_CMB⁴ = −4.41719e38 erg/s, compared with −4.23e38 erg/s
of total boundary work per second at step 27. Radiative flux, pressure
work, material inflow and gravity also enter the ledger. A small error
relative to total system energy does not establish accurate gas energy
or cooling. Audit the radiation boundary treatment and time dependence
before drawing conclusions about the collapse timescale.

## Exact restart on the z = 19 cloud

At revision `fd44f5e`, the first trial reached step 26 before an external
interruption. The checkpoint SHA-256 was
`002ad5c795e14f96d3c33c96c823bff98691fabb12f902a37cb98430de7339f3`.
The last saved time was 151503009764.2541 s (4800.84 yr). The independently
reduced signed energy imbalance was +3.57064e39 erg, 0.00444% of the
8.04109e43 erg in escaping H₂ lines. The central temperature reached
174.77754 K. The trial is a numerical control for the continuum flux audit.

An independent continuation from step 4 was interrupted before its first
accepted step. Both supervisors and both workers were absent. Copies
were preserved before clearing the stale locks. The latest checkpoint,
boundary, configuration and 85 input and source digests were verified
for each run. Resuming the branch from disk produced steps 5 and 6.
All 31 comparisons passed, including full checkpoint states and the
individual explorer payloads at steps 4, 5 and 6. File offsets differ
because the branch does not contain steps 0–3. No data from the branch
were appended to the parent.

To reproduce the check, use the same one-thread optimized environment,
the four-step prefix above, and a separately launched longer reference.
For the final comparison use the checkout containing the test.

```sh
bin/titan run z19 --nz 100 --h2-tables "$T" --compatible-gravity-work --steps 26 --every 1 --snap 1 --out "$D/z19-control"
bin/titan branch "$D/z19-first-four" --out "$D/z19-check" --steps 2 --h2-tables "$T" --every 1 --snap 1
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. test/check_h2_branch.jl "$D/z19-control" "$D/z19-check"
```
