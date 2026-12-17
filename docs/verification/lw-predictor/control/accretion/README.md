# Can a faint Lyman–Werner band set the step?

[Controller](estimates.csv) · [Newton stopping](steps.csv) ·
[Chemical sensitivity](sensitivity.csv) · [Heating response](heating.csv) ·
[Roundoff](roundoff.csv) · [Replays](cases.tar.xz)

Keep Run 96 fully coupled. All three independently restarted steps
reproduced the complete saved states. Removing group 3 from the maximum
at fixed stages changes none of the three time errors. Neither the
LW energy nor its flux set the largest correction in 29 Newton updates.

| Step | Limiting quantity | Shell | Normalized error | LW error | Newton | GMRES |
|---|---|---:|---:|---:|---:|---:|
| 230 | density | 8 | 0.887 | 0 recorded | 8 | 22 |
| 578 | H₂ fraction | 7 | 0.823 | 1.19 × 10⁻⁹ | 13 | 47 |
| 1043 | infrared energy | 32 | 0.363 | 3.46 × 10⁻¹¹ | 8 | 24 |

For the timestep estimator Titan adds 5% of local final total radiation
energy to each stage energy before taking logarithms. This strongly
suppresses faint bands. A zero can result from rounding. The high
precision calculation in roundoff.csv tests only the recorded shell
in a tie. Newton uses a separate energy and face flux scale involving
10⁻¹⁰ of the corresponding total. These measurements cannot attribute
all GMRES work or line search behavior. The [earlier eleven matched
trials](../collapse/history/hot/README.md) changed the LW weight inside
GMRES and saved 12 of 1,431 linear iterations, with equal Newton and
formal transfer counts.

## Direct loss and gas exchange

At fixed gas state and inclusive outward H₂ column the forward loss
coefficient per molecule is C f_sh E₃, with C from the actual group
width in PrimordialNet. The reverse term is independent of E₃.
A change δE₃ over duration h gives a direct change scale
xH₂ h C f_sh |δE₃| in absolute H₂ fraction. Using δE₃ = E₃ at step
1043 gives a peak of 8.30 × 10⁻¹⁰ across shells. The responsible
shell is hotter than the documented shielding range of 10–10,000 K.
Inside that range the maximum is 2.68 × 10⁻¹⁴ (fit_absolute).
All results are instantaneous sensitivities scaled by
the step duration. A pulse between samples or feedback on the gas
can invalidate an inference about integrated losses.

The same band can be important for thermal balance. At step 1043
its energy fraction reaches 0.14155 in shell 11. On a copy, perturb
group 3 energy and flux by one part per million, the configured
Newton tolerance. Recompute absorption, emission and line terms
with the material fixed. The sum across groups of absolute specific
heating changes multiplied by Δt/cₛ² reaches 21.34 in shell 1.
Here cₛ² = (5/3)P/ρ. The signed sum is also positive and nearly
as large. The coupled solver can readjust radiation and gas on a
short relaxation time. This experiment measures stiffness and does
not predict a temperature increment or a defect in the saved solve.

## Decision for future work

Use cheap predictions in weak regions only if they save measured work.
Evaluate the change in molecular loss, gas heat, momentum and transport
into other shells against each equation's existing error allowance.
Recheck the current source and shielding at both stages and fall back
to the coupled solve when an allowance is exceeded or the field
brightens. Retain the full residual, conservation and positivity checks.
The estimated chemical loss alone cannot authorize skipping the solve.
The [direct photon exchange gap](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/through254/README.md#does-the-chemistry-have-a-matching-photon-term)
also needs resolution before stellar UV predictions. The pressure and
heating responses here use the existing continuum and line terms.

The strongest speed lead in this sample is the IR error in shell 32.
[Separate recovery tests](../../../infrared-recovery/README.md) already
probe that mechanism. This sample has no rejected attempts and gives
no general speedup estimate.

Run 96 yielded one CPU for analysis. Exclude steps 1049–1050 and
1052–1053 from throughput estimates because their elapsed times can
include these pauses. The stored steps used here predate those pauses.

## Reproduce

Use Python 3.11+, HDF5 tools and Bash in the verification checkout.
The archive holds the six Run 96 checkpoints, configuration, boundary,
provenance, observed solver sources, selected solver rows and traces.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/lw-predictor/control/accretion
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/cases.tar.xz" -C "$w"
python3 -B test/check_lw_limits.py --sensitivity "$w" "$w/check" "$w/observe"
python3 -B test/check_lw_components.py "$w/r96" "$w/observe" "$w/check/heating.csv"
python3 -B test/check_lw_roundoff.py "$w/observe/errors.csv" "$w/check/roundoff.csv"
for f in steps estimates heating roundoff sensitivity; do
    cmp "$w/check/$f.csv" "$p/$f.csv"
done
python3 -B -m unittest test_lw_control test_lw_dose
```

To rerun the observed solves, use Julia 1.12.6 with X set to the
precompiled solver at `6607545c565d626c57a2536a90d3b4e5048c1388`
and LIT set to the verified tables. Each process uses a single core.
The solver and transfer settings are unchanged.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
j=(julia --startup-file=no -t1 --compiled-modules=existing --project="$X")
r="$w/r96"
cases=("$r" r96 230 "$r" r96 578 "$r" r96 1043)
"${j[@]}" test/lw_limits.jl "$LIT" "$w/new" "${cases[@]}"
"${j[@]}" -O1 test/lw_hold.jl "$LIT" "$w/new/hold.csv" "${cases[@]}"
"${j[@]}" -O1 test/lw_exchange_components.jl "$LIT" "$r" "$w/new/components.csv" 230 578 1043
diff -r "$w/observe" "$w/new"
```
