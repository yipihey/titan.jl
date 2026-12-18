# Why is the optical radiation residual so large?

**Rapid absorption amplifies tiny changes in the radiation energy.**
On the four steps in the [energy and isotope comparison](../README.md),
group 2 accounts for more than 99.9% of the integrated absolute
radiation residual. Correcting this group alone before refreshing H₂
reduces the residual by a factor of 13.4. This comes at a cost of 18
additional GMRES iterations and has little effect on the state over
this interval. Keep the correction experimental.

[Radiation totals](totals.csv) · [Energy comparison](energy.csv) ·
[Local responses](responses.csv.xz) · [Atomic transitions](lines.csv) ·
[Raw records and profile differences](records.tar.xz)

## Coupled replay

All runs start at Run 100 checkpoint 623. The two cases below use
the paired gas energy and isotope treatment. They agree on both words
of every endpoint clock and the four step durations over 8,435.5071 s.
Each uses the same solver tolerances, 48 Newton iterations, 21 H₂
transfers and three reuses with no rejected steps.

| Accepted calculations | Paired | With group 2 correction |
|---|---:|---:|
| Integrated absolute radiation residual (erg) | 1.3824 × 10³⁶ | 1.0337 × 10³⁵ |
| Largest shell residual / final radiation energy | 1.321 | 0.1177 |
| Absolute energy imbalance after wider gas storage check (erg) | 2.08450 × 10³³ | 2.08474 × 10³³ |
| Total escaping H₂ energy (erg) | 1.6641863248643358 × 10⁴⁰ | 1.6641863248643358 × 10⁴⁰ |
| GMRES iterations | 197 | 215 |
| Median advance time after step 624 (s) | 20.09 | 20.79 |

The gross sum uses absolute values over groups, stages and shells with
TR-BDF2 time weights. The local ratio uses all groups in one shell.
Exchange can cancel in the combined thermal equation, so this ratio
alone cannot quantify temperature or spectrum errors. The timing
sample consists of three one-thread steps per case on the laptop.
Peak process RSS including compilation was 3.76 and 3.77 GB.

Across the eight saved stages the largest absolute differences were
2.91 × 10⁻¹¹ K in gas temperature, 1.21 × 10⁻¹⁵ in the hydrogen
fraction bound in H₂ and 9.06 × 10⁻¹² erg cm⁻³ in group 2 energy
density. The largest change in group 2 flux normalized to its stage
peak was 2.04 × 10⁻¹². The comparisons include checkpoint remainders
for density and energy. This short test has no appreciable nuclear
burning. Its timing and accuracy results need checks in later regimes.

## What was corrected?

In this configuration group 2 spans 0.7551–11.2 eV. The atomic bound–bound
and two-photon powers enter that group according to their transition
energies. The explicit H₂ line loss is accounted for separately. The
usual solver can already correct radiation when a held-field gas
check fails. Here one additional proposal is made before each H₂
refresh, after the ordinary gas checks. Only group 2 in the 29
combined thermal shells is eligible, subject to the existing floor mask.

The proposal uses the negative group residual divided by
`V/h + θ m c κ_E`, the storage and absorption slope for stage duration
h. It holds opacity, emissivity, line power and transport fixed for this
estimate. The full residual is then recomputed with the same held H₂
field. All 16 proposals passed the existing correction budget, row
type, gas, radiation, Newton merit and convection checks. The largest
relative change proposed was 2.04 × 10⁻¹⁵. Every subsequent transfer,
stage and timestep test still runs. No accepted checkpoint is patched.

## Why does a residual remain?

Consider the first stage of step 624 in shell 15 of the paired run.
The following powers are signed as in the radiation equation.

| Term | erg/s |
|---|---:|
| Continuum absorption | +2.368359772604758 × 10⁴⁷ |
| Continuum emission | −2.368359746785262 × 10⁴⁷ |
| Net atomic line emission with reversed sign | −2.581949424064718 × 10³⁹ |
| Radiation storage | +1.02438 × 10³⁰ |
| Transport and work | +2.11797 × 10³⁰ |
| Residual using unrounded inputs to the table | +1.79681 × 10³² |

The independent check uses exact rational arithmetic on the binary64
coefficients and both words of the old and new energies. The difference
from the actual solver residual is only 1.74 × 10²³ erg/s here. The
stored coefficients and level populations can themselves carry rounding
error. The check cannot restore precision lost before assembling the row.

A fractional group energy change of −1.513 × 10⁻¹⁵, about 12 high-word
spacings, nearly zeros the residual with frozen coefficients. On
re-evaluation the atomic power instead increases by 1.77329 × 10³¹
erg/s. This leaves −1.77329 × 10³¹ erg/s in the equation. The continuum
coefficients made no measurable contribution to that difference.
The same diagnostic at the peak shell of each stage of all four
trajectories found changes in atomic power in six of 32 probes.
Changing the high word by just one spacing can also change this power.
These probes use private copies of the saved stages.

The independent atomic replay matches the recorded group power for H I,
He I and He II. It captures ordinary and two-photon transitions with
changed inputs. For each transition evaluate the initial power, replace
only the level populations, then replace the radiation factors. In the
example above, the population contribution is zero. The radiation
factors contribute +1.53154 × 10³¹ erg/s, rounding in the individual
line expressions contributes +2.41744 × 10³⁰ erg/s, and accumulation
contributes +5.33 × 10²³ erg/s. H I transitions between principal
levels 3 and 2 account for 99.8% of the measured **change** in line
power. This fraction does not describe the emitted spectrum.

The large residual after the first proposal is therefore sensitive
to the radiation dependence of the atomic rates. A useful follow-up
is to include that response in the local slope and evaluate the cost
and residuals over longer intervals. These results give no reason
to change the H₂ coupling tolerance.

## Reproduction

The compact audit uses Python 3.12 and XZ in the verification checkout.
The step records include both independent ledger evaluations. In
`responses.csv`, powers are in erg/s, `shift_relative` is dimensionless,
`unit` is the summed effect of one binary64 spacing in each source
coefficient, and `lower_response` and `upper_response` are changes in
material power beyond the explicit absorption slope at adjacent
high words. The latter probes set the energy remainder to zero.

```bash
export PYTHONPATH=test:scripts
report=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/transport/work/density/tolerance/energy/group2
(cd "$report" && shasum -a 256 -c checksums.sha256)
work=$(mktemp -d)
tar -xJf "$report/records.tar.xz" -C "$work"
python3 -B -m unittest test_formation_group2 test_formation_split test_formation_tolerance test_formation_density test_cloud_isotopes test_cloud_storage
python3 -B test/check_formation_group2.py "$work" "$work/checked"
python3 -B test/check_formation_atomic.py "$work" "$work/lines.csv"
python3 -B test/check_formation_split.py "$work/results/steps.csv" "$work/energy.csv"
cmp "$work/checked/totals.csv" "$report/totals.csv"
cmp "$work/lines.csv" "$report/lines.csv"
cmp "$work/energy.csv" "$report/energy.csv"
xz -dc "$report/responses.csv.xz" | cmp - "$work/checked/responses.csv"
```

For the numerical replay first run the [parent comparison](../README.md#reproduction)
in a fresh directory. Keep its `work` with all three trajectories,
`u`, `H`, `LIT` and thread settings. Set `report` above. The scripts
pin the solver files and install all changes within the Julia processes.
Use a separate output directory for the new audit of all four trajectories.

```bash
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O1 test/formation_group2.jl "$LIT" "$u/cloud101" "$work/group2"
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O0 test/measure_formation_group2.jl "$LIT" "$u/cloud101" "$work" "$work/stage" control split paired group2
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O0 test/formation_atomic_lines.jl "$LIT" "$u/cloud101" "$work" "$work/atomic.csv" control split paired group2
python3 -B test/check_formation_group2.py --profiles "$work" "$work/difference.csv"
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O0 test/measure_formation_split.jl "$LIT" "$u/cloud101" "$work" "$work/probes4" control split paired group2
python3 -B test/check_formation_split.py "$u/cloud101" "$work" "$work/probes4" "$work/results4" control split paired group2
record=$(mktemp -d)
tar -xJf "$report/records.tar.xz" -C "$record"
for f in stage/{budget,response}.csv atomic.csv group2/{proposals,sequence}.csv difference.csv; do
  cmp "$record/$f" "$work/$f"
done
cmp "$work/results4/steps.csv" "$record/results/steps.csv"
cmp "$work/results4/summary.csv" "$report/energy.csv"
```
