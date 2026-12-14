# Sensitivity of the collapse to HD balance

At step 210 the central H₂ exchange sink fell by a factor of
49 million when only the neutral HD collisional dissociation rate
was changed to close the [neutral reaction cycle](../README.md).
The central temperature moved by 0.00489 K over that interval.
The much larger uncertainty is which balance ratio is appropriate.

## Thermodynamic check

All columns below refer to n(HD) n(H) / [n(D) n(H₂)]. Compare the
[measurements](ctrl.csv) at the same gas temperatures.

| Step | T (K) | Two associations | Neutral exchange | Ion pairs | EOS | Independent thermal |
|---:|---:|---:|---:|---:|---:|---:|
| 186 | 1826 | 1.256 | 3.695 | 1.983 | 0.816 | 2.206 |
| 195 | 2076 | 1.222 | 3.989 | 1.926 | 0.794 | 2.161 |
| 210 | 2835 | 1.158 | 4.492 | 1.815 | 0.752 | 2.087 |

* The two associations use B = exp[(D₀,HD − D₀,H₂) / kT].
  The exchange ratio is k₅₄/k₅₅. The high-temperature k₅₅
  expression agrees with reaction 40 of [Glover & Abel (2008)](https://arxiv.org/pdf/0803.1768).
  Combining the two charged exchange pairs gives k₅₀k₅₂/(k₅₁k₅₃).
* Titan assigns D and HD the corresponding H and H₂ internal
  partition functions. Along a neutral exchange the excess terms
  cancel. Translational partition functions give the extra factor
  [(mH + mD)/(2 mD)]³ᐟ². This product with B also follows from
  differentiating Titan's full Helmholtz energy density along the
  reaction at the saved state. The [derivative check](../../../../../../scripts/cloud_hd_endpoint.jl)
  uses Q exp[−(df/dq)/kT], with Q the measured concentration
  quotient and q the number of forward reactions per cm³.
* The [thermal comparison](thermal.csv) takes the translational
  result times (2/3) Q_HD/Q_H₂. The molecular partition functions
  include spin weights. The atomic electronic weights cancel and
  the atomic nuclear weights give 2/3, following [Zúñiga et al.
  (2021), Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8543445/).
  The [benchmark](../../../../../../scripts/hd_partition.py) interpolates
  their [equilibrium tables](https://doi.org/10.1021/acs.jpca.1c06468.s002)
  linearly at 1 K spacing. It keeps Titan's binding energies fixed
  and assumes dilute gas, equilibrium spin populations and ground
  state atoms. This tests the equilibrium limit. The actual cloud
  also experiences radiation, advection and time-dependent chemistry.

## Independent coupled intervals

Each replay starts one accepted step earlier. The [controls](ctrl-steps.csv)
reproduce all saved state variables exactly. The [association probe](association-steps.csv)
uses ln K_HD = ln K₂ + ln(k₅₅/k₅₄) for the inverse of neutral
three-body formation alone. Neither H⁻ nor photon inverses change.
This isolates the effect of that pair and leaves other inconsistencies.
The patch exists only in memory in a separate diagnostic process.

| Interval ending | ΔT centre (K) | Max absolute ΔxH₂ | Max absolute ΔxHD | Relative change in escaping H₂ energy |
|---:|---:|---:|---:|---:|
| 186 | +0.00144 | 1.03e−7 | 8.03e−8 | +1.29e−7 |
| 195 | +0.00209 | 1.66e−7 | 1.22e−7 | +1.51e−7 |
| 210 | +0.00489 | 3.16e−7 | 2.81e−6 | +1.06e−7 |

Maxima in the [endpoint data](association.csv) cover all 100 shells.
Abundances measure fractions of hydrogen nuclei in H₂ and deuterium
nuclei in HD. Each comparison matched both clock words in one
accepted step without retries. At 195 the energy imbalance changed
from +2.95e39 to +2.05e39 erg, far exceeding the change in escaping
H₂ energy of +1.60e36 erg. Small differences in escape and temperature
should not be interpreted as resolved physical effects.

The [second probe](reverse-incomplete.csv) instead set k₅₅ = k₅₄/B.
It failed the timestep error check 15 times on the first interval
attempted, ending at 1e−4 s without advancing the clock. No later
intervals were attempted in this process. Abruptly changing a fast
reaction on a previously evolved state imposes a new relaxation.
This failure cannot evaluate a trajectory initialized with consistent
rates. No probe was promoted to the solver or used to continue Run 56.

## Repeat

Use the [Run 56 solver and data](../../../README.md) with the
[verified prefix through 210](../README.md#reproduce). Each process
uses one thread. The first step compiled substantial code. Timing
and cumulative allocation columns are local measurements.

```sh
b=docs/verification/z19-wide/three-body/hd-cycle
pin="$check/through-210/prefix.sha256"
tmp=$(mktemp -d)
curl -fLsS https://ndownloader.figshare.com/files/31003666 -o "$tmp/jp1c06468_si_002.zip"
python3 -B scripts/hd_partition.py "$tmp/jp1c06468_si_002.zip" "$b/cycle.csv" > "$tmp/thermal.csv"
cmp "$tmp/thermal.csv" "$b/coupled/thermal.csv"
for model in control association
do
  d="$tmp/$model"
  julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
    scripts/cloud_hd_replay.jl "$TABLES" "$RUN" "$pin" "$d" "$model" 210 195 186
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
    scripts/cloud_hd_endpoint.jl "$TABLES" "$RUN" "$pin" "$d/endpoint.csv" "$d" "$model" 186 195 210
  name=$model
  if [ "$model" = control ]; then name=ctrl; fi
  cmp "$d/endpoint.csv" "$b/coupled/$name.csv"
done
python3 -B test/check_hd_replay.py "$b/coupled"
# Expected failed switch. Verify the reason in 210/incomplete.csv.
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_hd_replay.jl "$TABLES" "$RUN" "$pin" "$tmp/reverse" reverse 210 195 186
```
