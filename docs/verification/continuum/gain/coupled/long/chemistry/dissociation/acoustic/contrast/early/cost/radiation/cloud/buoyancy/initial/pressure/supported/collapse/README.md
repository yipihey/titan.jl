# Pressure initialization through the first dense core

The [continuation through step 147](molecules/) follows three-body H₂
formation and compares local reaction rates with the whole cloud.

The [later density comparison](dense/) extends the test to three
states with peak density near 2.25e−15 g cm⁻³.

[Run 39](../reference/) resumed at step 23 and reached the requested
time 136853835481474.06 s (4.336636 Myr) at step 105. All 106 checkpoint
digests and the corresponding histories have been checked. This is an
initial condition sensitivity with the original 100-shell mesh, halo,
chemistry, equilibrium parcel response, active convection and coupled
H₂ transfer. It has no confirmed protostar. Run 39 predates the
[paired H⁻ correction](../../../../drivers/detachment/).

## At the same time

[Run 34](../../../../../combined/) reached this exact clock value at
step 242. The [field differences](fields.csv) and [force comparison](matched.csv)
refer to this one instant. The support moment uses the initial fitting
radius of 0.936148 pc throughout. About 728 M☉ are inside it by this
time. Central shell and density maximum are distinct locations.

| Quantity | [Original](end34.csv) | [Fitted](end39.csv) |
|---|---:|---:|
| Peak density (g cm⁻³) | 1.8413e−15 | 4.5034e−16 |
| Density at centre (g cm⁻³) | 1.0869e−15 | 4.5034e−16 |
| T at density maximum (K) | 677.18 | 602.50 |
| T at centre (K) | 1147.20 | 602.51 |
| Central fraction of H nuclei in H₂ | 0.009498 | 0.003577 |
| Central convective heat / H₂ loss | 1.012 | 7.35e−7 |
| Pressure support moment / gravity magnitude | 0.8270 | 0.8541 |

The endpoint powers do not determine the heat integrated over the
step. For the fitted cloud the checkpoint puts the maximum in shell
37. The [profile history](centre39.csv) uses the first maximum in
the stored Float32 log densities. Shells 35–38 tie at that precision.
The [original cloud history](centre34.csv) shows a much larger central
temperature excess. In both checkpoints the left edge is exactly
zero, the next edge is 2.0871e9 cm, and the residuals of the origin
mass and velocity constraints are below 1e−190 g and 1e−200 cm/s,
respectively.

## At comparable density

The two clouds collapse at different rates. For each run separately,
bracket the first crossing of the peak density with the two enclosing
checkpoints. Include [Run 37](../../../../../combined/core/grid/) as
a grid sensitivity using the original profile. This is a change in
spacing with the same shell count. The comparison does not measure
spatial convergence.

| Peak density threshold (g cm⁻³) | [34](34.csv) | [37](37.csv) | [39](39.csv) |
|---|---:|---:|---:|
| 1e−16 | 5.31 to 6.51% | 4.01 to 5.12% | 0.0063 to 0.0046% |
| 2e−16 | 9.22 to 11.18% | 7.81 to 9.84% | 0.0031 to 0.0026% |
| 4e−16 | 16.48 to 20.20% | 12.53 to 15.04% | 0.0022 to 0.0020% |

Each entry gives 100 (T_c / T_peak_density − 1) before and after
the crossing. These are samples, with no assumption of monotonicity
within the step. The fitted cloud shows little central excess through
this range. A later onset remains possible. The fitted cloud crosses
1e−16 in one step lasting 1.123 free-fall times at that density, using
√(3π/(32 Gρ)). The curvature controller accepts an estimated error
of 1.173 under its 1.2 acceptance rule. This does not certify adequate
time resolution. The [step 99 refinement](refinement/) tests this
interval with up to twelve accepted substeps.

## Integrated record

The [cost record](cost.csv) sums to 1676 s of recorded solver time
including cold compilation in steps 1 and 24. Steps 25–99 took 745 s
and the final six took 174 s. These times exclude initialization and
output between advances. The summed signed [energy imbalance](../reference/conservation.csv)
is +4.47e43 erg and the sum of its absolute values is 5.12e43 erg.
Integrated escaped H₂ energy is 2.8835e47 erg. The absolute imbalance
sum is 1.78e−4 of this energy. A small global residual places little
constraint on local errors at the centre.

## Reproduction

Start from [the first target](../) using the Run 39 solver and runtime
with the original table directory. The resume uses the accepted state
and recorded next proposal.

```sh
bin/titan resume "$RUN39" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 512 --until 136853835481474.06 --wall 14400
```

From the analysis checkout, set HERE to this directory. RUN34, RUN37
and RUN39 refer to the managed runs. Use the same recorded artifacts
for byte comparisons.

```sh
set -e
combined="$HERE/../../../../../combined"
python3 -B scripts/cloud_prefix.py --at-least "$RUN34" 242 "$combined/history"
python3 -B scripts/cloud_prefix.py --at-least "$RUN37" 276 "$combined/core/grid/smooth"
python3 -B scripts/cloud_prefix.py --at-least "$RUN39" 105 "$HERE/../reference"
python3 -B scripts/cloud_cost.py "$HERE/../reference" 0 23 24 99 105 | cmp - "$HERE/cost.csv"
python3 -B scripts/abn02_support.py "$RUN34" "$RUN39" 242/105 | cmp - "$HERE/matched.csv"
python3 -B scripts/compare_cloud_states.py "$RUN34/ck/ck_000000242.h5" \
    "$RUN39/ck/ck_000000105.h5" | cmp - "$HERE/fields.csv"
for n in 34 37 39; do
    case "$n" in
        34) root="$RUN34"; last=242;;
        37) root="$RUN37";;
        39) root="$RUN39"; last=105;;
    esac
    python3 -B scripts/cloud_density.py "$root" --shell 1 \
        --density 1e-19 1e-18 1e-17 1e-16 2e-16 4e-16 | cmp - "$HERE/$n.csv"
    if [ "$n" != 37 ]; then
        python3 -B scripts/cloud_density.py "$root" --steps "$last" --shell 1 | cmp - "$HERE/end$n.csv"
        python3 -B scripts/cloud_centre.py "$root" 1 "$last" | cmp - "$HERE/centre$n.csv"
    fi
done
```
