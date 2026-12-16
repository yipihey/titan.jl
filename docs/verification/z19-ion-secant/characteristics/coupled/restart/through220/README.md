# Run 66 through step 220

## Molecular gas and energy balance

The [reference trajectory](checked.csv) advanced 5.907 years to
4.35189606 Myr. The centre reached 1,925.26 K and
9.4654 × 10⁻¹⁰ g cm⁻³. The fraction of hydrogen nuclei in H₂
fell from 0.98247 to 0.93819. The [inner 44 shells](chemistry/integrated.csv)
destroyed a net 2.396 × 10⁴⁶ molecules per second out to
1.395 × 10¹⁴ cm. The whole cloud formed a net 1.671 × 10⁴⁷ per second.

The central [neutral binding power](chemistry/power.csv) was
−551.24 erg g⁻¹ s⁻¹, indicating absorption during dissociation.
Central H₂ line loss was 99.69 erg g⁻¹ s⁻¹. The binding estimate
counts only the neutral three-body pair. It is already represented
in the equation of state. The maximum adjacent-shell IR optical
depth reached 0.001427. The [streaming calculation](../../README.md)
is restricted to depths at or below 0.1. The cloud has not reached
the opaque or stellar phases.

The [sum of absolute adjusted energy defects](energy/closure.csv)
divided by escaping H₂ energy was 4.11 × 10⁻⁹ for these ten steps
and 7.86 × 10⁻⁷ for the entire trajectory. The largest remaining
unexplained term was 2.60 × 10⁻¹¹ of step escape or less. These are
discrete balance checks. The [step 206 refinement](../through210/refinement/README.md)
shows why local changes still need separate accuracy tests.

## A chemical consistency problem

The [HD cycle](hd/cycle.csv) previously seen in
[Run 57](../../../../../z19-density/hd-cycle/README.md) now accounts
for a substantial part of the central H₂ budget in Run 66. The
following rates are in molecules cm⁻³ s⁻¹. Positive exchange
consumes H₂ and forms HD. A negative HD association rate means
net HD dissociation.

| Step | Exchange toward HD | HD association | All HD channels | All H₂ channels |
|---:|---:|---:|---:|---:|
| 217 | 2,100.87 | −2,101.79 | −0.92 | −38,964 |
| 218 | 5,132.76 | −5,133.96 | −1.21 | −54,394 |
| 219 | 13,800.60 | −13,802.25 | −1.67 | −78,090 |
| 220 | 31,235.67 | −31,237.76 | −2.14 | −103,529 |

At 220 the exchange accounts for 30.17% of the net H₂ sink.
Most HD that forms by exchange dissociates again. The [rounding
audit](hd/balance.csv) finds that changing just the arithmetic of
the H₂ neutral pair to 256 bits at fixed inputs changes its net
rate by less than 3 × 10⁻⁶ molecules cm⁻³ s⁻¹.

For neutral association define K₂ = n(H)²/n(H₂) and
K_HD = n(H)n(D)/n(HD) in equilibrium. Consistent detailed balance
requires k₅₄/k₅₅ = K₂/K_HD. At step 220 the rate fits give
3.9503 and the association pairs give 1.2410. This comparison
tests the coefficients and does not require the gas to be in
equilibrium. With the ionic reservoirs held fixed, the [stationary
neutral cycle](hd/pool.csv) still carries a current of 31,236
molecules cm⁻³ s⁻¹.

An [offline thermal benchmark](hd/thermal.csv) gives 2.1863 using
the [Zúñiga et al. tables](https://doi.org/10.1021/acs.jpca.1c06468.s002),
Titan binding energies and the [dilute equilibrium assumptions](../../../../../z19-wide/three-body/hd-cycle/coupled/README.md).
The two Titan ratios differ from that benchmark in opposite
directions. The 30.17% share cannot be interpreted as a measured
30.17% error in the collapse. Changing one reaction on the fly
would alter the kinetic trajectory. All reference rates remain
unchanged.

## LW transport, performance and explorer

The maximum [fractional LW estimate](lw/lw-step.csv) at 220
was 1.066 × 10⁻¹⁵ in shell 97. It was 1.45 × 10⁻²³ at the centre.
All 403 new thin faces passed the flux bound. The cumulative
count remains 20 violations among 17,126 measurements. The
[innermost face](lw/history.csv) disagreed in sign with the LW
target at 218 and 219, bringing the cumulative count to 41. At
219 the power was +1.79 × 10⁵ erg s⁻¹ against a required
−4.04 × 10⁷ erg s⁻¹. The small chemical effect does not validate
the flux equation.

There were no retries. The [step timers](leg/cost.csv) totalled
798.82 s with peak process RSS of 6.64 GB. The solver used 440
Newton iterations, 7,774 GMRES iterations, 10,511 IR calls and
115 H₂ transfers. The [accelerated comparison](../through210/native/README.md)
is a separate trial and supplied no initial data to this leg.
In a [later adaptive replay](native/README.md) a change in Newton
counts altered the next timestep even with nearly identical time
errors. The clocks agree only through step 217.

The [binary replay](view) contains 221 frames and compresses
12,818,000 decoded profile bytes to 3,598,825. The new verification
driver rebuilt the existing view byte for byte. All ten tables
and exports matched. Mobile and desktop tests found four ambiguous
maxima of Δt times the net H₂ destruction or formation rate per
molecule among the ten new frames. At 214, shells 1 and 6 have
identical displayed ratios despite a relative difference of
1.79 × 10⁻⁸ when using checkpoint densities and abundances.

The browser retains the innermost maximum of the displayed values.
The history column `chem_peak_candidates` and radial column
`chem_peak_possible` identify how many shells and which shells
can realize the maximum. The corresponding LW columns start with
`lw_`. Each bound allows half a Float32 spacing on the stored log
density, two log elemental mass fractions and H₂ fraction, keeping
the encoded rate fixed. The checkpoint maximum lay within the
candidate set in every test. These bounds exclude rate and solver
errors. The public manifest matched the local frame index and all
195 retired routes returned HTTP 404.

## Reproduction

Use the [previous setup](../through210/README.md#reproduction)
with the pinned project `S` at `7dafa1ed`, one thread per numerical
library and a fresh output directory. The first command checks the
archived view without integrating the cloud. The HD audit takes the
original unmodified supplementary ZIP, verified by SHA-256.

```bash
export PYTHONPATH=test:scripts
v="$r/through220"
python3 -B test/check_stream_archive.py "$v"
"${j[@]}" scripts/stream_hd_cycle.jl "${inputs[@]}" "$v" "$OUT/hd"
python3 -B test/check_hd_cycle.py "$OUT/hd/cycle.csv" "$v/chemistry/centre.csv" 211 220
python3 -B test/check_h2_rounding.py "$OUT/hd" "$v/chemistry/centre.csv" > "$OUT/hd/balance.csv"
python3 -B scripts/cloud_neutral_pool.py "$OUT/hd/cycle.csv" > "$OUT/hd/pool.csv"
curl -fLsS https://ndownloader.figshare.com/files/31003666 -o "$OUT/isotopes.zip"
python3 -B scripts/hd_partition.py "$OUT/isotopes.zip" "$OUT/hd/cycle.csv" > "$OUT/hd/thermal.csv"
diff -r "$v/hd" "$OUT/hd"
```

The restart driver reproduces step 210 from 209 and compares
material state, radiation history, profiles and work before
using the original 210 bundle. To repeat the leg alone, prepare
a seed from the previous archive.

```bash
prior="$r/through210"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$prior/cloud.h5" "$OUT/seed"
cp -R "$prior"/checkpoint-{209,210} "$OUT/seed/"
"${j[@]}" -L scripts/stream_energy_observer.jl scripts/cloud_stream_observe.jl \
    "${inputs[@]}" "$OUT/seed" "$OUT/leg220" 210 220
for name in steps stages parent-stages; do cmp "$OUT/leg220/$name.csv" "$v/leg/$name.csv"; done
```

Full chronological verification requires the earlier working series
`through210` with its restart list and the corresponding earlier
stage, energy and Newton evidence. Use a separate verification checkout
or a scratch history tree with the same layout and a fresh destination
for `through220`. The driver reads prior leg boundaries from the
restart list. The same commands support longer legs with a different
stop number. The browser command expects a local explorer already
serving the checked view.

```bash
python3 -B test/verify_stream_leg.py "$OUT" 220 --history "$HISTORY" verify \
    "$S" "$TABLES" "$Y" "$pin" "$OUT/schedule.csv"
python3 -B test/verify_stream_leg.py "$OUT" 220 --history "$HISTORY" pack "$OUT/repacked"
diff -r "$OUT/view220" "$OUT/repacked"
NODE_PATH=$(npm root -g) python3 -B test/verify_stream_leg.py "$OUT" 220 --history "$HISTORY" browser "$URL"
```
