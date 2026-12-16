# When does the compression reach the same gas?

At a [shared endpoint](endpoint/README.md) the two 115-shell trials
still differ in molecular abundance by 0.05363 in original shell 22.
The accumulated direct LW loss there is below 6.43 × 10⁻⁹.

The [first grid comparison](../README.md) showed why the H₂ and pressure
profiles needed more spatial resolution. By 200,000 s, the two grids with
temperature reconstruction differ by **37.6% in pressure at original
shell 19**. Much of this discrepancy tracks when the gas compresses.
Differences in velocity and chemical composition persist even at similar
mean density.

[Sample times and values](results/bracket.csv) · [Largest discrepancies](results/comparison.csv) ·
[Density crossings](at-density.csv) · [Costs and errors](results/summary.csv) ·
[Integrated heat](results/heating.csv)

## Comparing the two temperature reconstructions

Use the same original enclosed mass boundaries on every grid. Compute
total mass divided by total shell volume, volume-weighted pressure,
mass-weighted temperature and H₂ fraction, and velocity on the original
outer face. The 145-shell reference is step 187 at 200,013.8954 s.
The first 115-shell sample after that time is at 200,413.6708 s.
Comparing all four pairs of samples bracketing 200,000 s gives pressure
differences of 32.1% to 40.5% at shell 19, relative to the fine grid's
later pressure.

Now use the fine sample's density as a marker independently in each
original shell. Search for adjacent stored samples rising through that
density up to the first sample at or after the reference time. Retain
both states. Only a unique upward crossing qualifies. No interpolation,
extrapolation, clock shifts in the data, or forces derived from these
averages enter either simulation.

| Original shell | Lead of 115-shell run (s) | ΔP relative to reference | ΔT (K) | Δu at outer face (km/s) |
|---|---:|---:|---:|---:|
| 1 | 6,202 / 5,581 | −0.35% / +3.66% | −43 / +467 | −0.0074 / −0.0038 |
| 19 | 4,344 / 3,730 | −1.72% / +2.56% | +111 / +339 | −0.697 / −0.673 |
| 20 | 157 / −400 | −3.43% / +2.33% | −47 / +218 | −2.533 / −2.439 |

The values before and after each slash correspond to the lower and upper
density samples. Differences subtract the fine reference. A positive
lead means earlier compression. Shell 19 encloses 3.617 × 10³⁰ g. The
reference mean density is 0.0095063 g/cm³. At the crossing the 115-shell
run has 0.00155–0.00156 fewer H nuclei in H₂ per H nucleus. It has
accumulated about 4.32 × 10¹⁰ erg/g more viscous heating, compared with
6.07 × 10¹⁰ erg/g on the finer grid. Neither the timing nor the energy
partition has converged.

For the centre, the 4,367 K temperature difference at the later samples
shrinks to the range shown above. The mean-density comparison cannot
explain the velocity difference at face 20 using one overall time offset.
At shell 21 the 115-shell grid has no qualifying upward crossing in this
prefix. The largest H₂ discrepancy there at the later times is 0.01492
in absolute H-nucleus fraction. This is much larger than the direct
LW destruction in the entire cloud during the test. The three refined
histories include 3,536 accepted Newton corrections. LW led 719 and
never failed alone.

## Reproduce and inspect

Run from the verification checkout with the same Python environment as
the parent study. The second command serves the comparison locally.

```sh
bash test/verify_ion_phase.sh /tmp/titan-phase
bin/titan explore --cloud-mesh /tmp/titan-phase/view
```

Select fine shell 44 at 55.5594 hours. The density panel groups the four
fine children of parent 19 and the two children in each 115-shell run.
The upper plots continue to show the individual native shells. The CSV
download includes both time words, original shell, experiment hashes,
density, pressure, temperature, molecular fraction, velocity and mass.
The diagnostic file above also gives integrated work and heating.
All units are cgs. Only density and pressure differences in that file
are relative. The remaining differences are signed subtractions.

The continuation archive adds accepted steps 44–155 (flat), 40–154
(115 T) and 43–187 (145 T) to the earlier archive, with no overlapping
steps. It retains all checkpoints and the tests check the complete
history again. To exercise the browser with Playwright installed,
run `node test/ion_phase_view.cjs "$URL" /tmp/titan-phase/at-density.csv`
with the local base URL, including its trailing slash.
