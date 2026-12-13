# Cold-shell energy balance after the initial split

The [paired-rate experiment](../) reached its 128-step budget after
964.633 yr. [Shell 83](late83.csv) is at 2.43382 K and
[shell 84](late84.csv) is at 235.502 K. The final 64 advances cover
only 5428.75 s, including 19 steps with retries. The [cost record](cost.csv)
includes interruptions during tests. Treat wall timings as elapsed
costs only. This endpoint is neither physical equilibrium nor an
acceptable initial state for further stellar evolution.

## What powered the radiation?

The [gas exchange](energy.csv) includes continuum and grouped lines.
The separately transported H₂ term is listed independently. Values
below are instantaneous, in erg g⁻¹ s⁻¹. Positive values heat the gas.

| Step | T (K) | Convection | H₂ | Total grouped exchange | H in group 2 |
|---:|---:|---:|---:|---:|---:|
| 19 | 163.72 | −0.30914 | −6.11e−5 | −0.000481 | −0.000432 |
| 33 | 17.63 | −1.39777 | +1.86e−7 | −0.04004 | −0.03878 |
| 39 | 5.32 | −1.46165 | +1.83e−7 | −1.76224 | −1.71081 |
| 41 | 3.55 | −1.47353 | +1.74e−7 | −2.46803 | −2.39613 |
| 128 | 2.43 | −1.47977 | +1.60e−7 | −2.02437 | −1.96542 |

[Group 2](groups.csv) covers 0.7551–11.2 eV. H is the hydrogen
atom's net bound-bound and two-photon term. It is included in
the grouped exchange. HD contributes in group 1. Each of 256
shell samples was checked against all six groups and the original
shell replay, including the [first 33 steps](../energy.csv).
The grouped loss overtakes convection between steps 38 and 39,
long after the strong convective transport begins.

A large radiative loss need not extract that much kinetic energy
from the gas particles. Titan includes binding in the gas energy.
The [checkpoint comparison](binding.csv) measures changes of
specific internal energy e, the H ionization contribution
13.59843449 eV × x(H⁺) × H nuclei per gram, and a translational
temperature estimate. For the last, multiply ΔT by the mean of
3 P_gas/(2 ρ T) at the two endpoints. Divide all three differences
by the elapsed time. Compare with separate endpoint trapezoids
of the source terms over **every** intervening saved step.

| Steps | Δe/Δt | H ionization | Temperature estimate | Convection | Grouped exchange |
|---|---:|---:|---:|---:|---:|
| 19–33 | −0.71797 | −0.00150 | −0.71619 | −0.71762 | −0.00154 |
| 41–44 | −3.81211 | −2.34474 | −1.46730 | −1.47659 | −2.31725 |
| 64–128 | −3.50404 | −2.03231 | −1.47169 | −1.47977 | −2.02441 |

The late H ionization energy decrease accounts for about 58% of
the drop in e. The temperature estimate tracks convection within
1% over each listed interval. This comparison is at a fixed radius.
Advection, particle count, molecular and excitation energies, and
nonideal corrections preclude an exact identification of terms.
In particular this does not validate the atomic rates at a few kelvin.
A cold-shell temperature floor would hide the effect being tested.

## Reproduce

Use the Run 41 solver and environment in the [paired-rate report](../).
HERE denotes this directory and OUT a fresh scratch directory.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py --at-least "$RUN41" 128 "$HERE"
replay() {
    julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
        "$1" "$RUN41" "$HERE/prefix.sha256" "$OUT/$2" "$3" 128 "$4"
}
replay scripts/cloud_shell.jl shell 34 84
python3 -B test/check_cloud_shell.py "$RUN41" "$OUT/shell" 34 128 84 | cmp - "$HERE/check.csv"
replay scripts/cloud_exchange.jl exchange 1 83
python3 -B test/check_cloud_exchange.py "$RUN41" "$OUT/exchange" "$HERE/.." "$OUT/shell"
cmp "$OUT/exchange/groups.csv" "$HERE/groups.csv"
python3 -B scripts/cloud_binding.py "$RUN41" "$OUT/exchange/energy.csv" 83 1 19 33 39 41 44 48 64 128 | cmp - "$HERE/binding.csv"
python3 -B scripts/cloud_cost.py "$HERE" 33 44 48 64 80 100 128 | cmp - "$HERE/cost.csv"
for k in 83 84
do
  python3 -B scripts/cloud_chemistry.py "$RUN41" 45 128 --zone "$k" | cmp - "$HERE/late$k.csv"
done
```
