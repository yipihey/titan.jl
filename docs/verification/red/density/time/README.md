# Time resolution of the red startup wave

Compare [Run 49](../matched/README.md) with Run 50, a new start with
16 times tighter time tolerance. Both start from the same reconstructed
red cloud. The first 22 advances, through 948 yr, give identical
measurements because the controller chooses the same steps. After
that the two runs have just one common output at 171343864040.43484 s
with zero low clock component. No interpolation is used. See the
[24 pairs](paired.csv) including the initial state.

| At 5,429.56 yr | Run 49 | Run 50 |
|---|---:|---:|
| Relative time tolerance | 0.005 | 0.0003125 |
| Accepted steps | 27 | 33 |
| Central temperature (K) | 257.028 | 256.034 |
| Central density (g/cm³) | 1.93456 × 10⁻¹⁸ | 1.92340 × 10⁻¹⁸ |
| Peak positive face velocity (km/s) | 0.01194 | 0.01785 |
| Radius at this face (pc) | 0.002885 | 0.002237 |
| Peak outward shell Mach number | 0.00701 | 0.01050 |
| Mass moving outward inside the plateau (M☉) | 0.01313 | 0.00895 |
| Outward RMS speed over the plateau (km/s) | 0.00332 | 0.00383 |
| Net mass gain inside the plateau (M☉) | 0.002898 | 0.002844 |
| Peak turbulent speed anywhere (cm/s) | 0.03871 | 0.09457 |
| Largest positive H₂ cooling share | 6.33332% | 6.33334% |
| Escaped H₂ energy (erg) | 4.361340 × 10⁴⁴ | 4.361345 × 10⁴⁴ |
| Signed total energy imbalance (erg) | −2.551 × 10³⁹ | −5.303 × 10³⁹ |

The [field differences](fields.csv) are normalized to Run 49. The
largest pointwise fractional changes are 0.433% in temperature and
0.646% in density. Maximum absolute changes in both are in shell 116.
The difference in cumulative H₂ escape is 1.32 parts per million.
Both total energy residuals exceed that energy difference in magnitude.
Do not infer a physical accuracy of one part per million from the
agreement. The peak outward speed rises by 49.5% and shifts inward.
Both the velocity amplitude and the turbulent response are sensitive
to temporal resolution. The small absolute speeds and the maximum
turbulent pressure fraction of 2.46 × 10⁻¹² through this comparison
help quantify their importance. The result does not validate the
convection model or establish a converged wave amplitude.

The [tighter run](refined-wave.csv) first records outward velocities at
3,983 yr. Its sampled peak mass in outward motion is 0.01921 M☉,
close to the 0.01923 M☉ in [Run 49](baseline-wave.csv). The core edge
keeps moving inward in both. Run 49 subsequently returns to all-inward
flow at 7,316 yr, then has more outward samples at steps 31–33, 36–38
and 45–46. Its largest outward shell Mach number through step 50 is
0.01127 at 14,104.5 yr. All outward shell motion remains inside the
original plateau at the sampled times. At 34,345.6 yr the plateau
has gained 0.04593 M☉. The tighter run ends at the earlier common
time, so this recurrence has only been measured at one time tolerance.

## Repeat the comparison

Use the [Run 49 recipe](../README.md) for FIT, including its original
solver, tables, Julia manifest and thread settings. For TIGHT make a
fresh start from that same revision f88990ef with the following options.

```sh
bin/titan run eulerian --red-density --cloud-msun 20000 --nz 200 --rtol 0.0003125 \
  --compatible-gravity-work --h2-tables "$TABLES" --cia --every 1 --snap 1 \
  --steps 128 --wall 2700 --until 1.7134386404043484e11 --out "$TIGHT"
```

Run the checks from the analysis checkout. The clock comparison checks
both components in each checkpoint against the solver and diagnostics.
It verifies the initial state, boundary, manifest, git revision and
patch, configuration except the decrease in dterr_rtol, and grid.
The original FIT was [continued](../matched/README.md) after step 27.
The additional baseline-wave rows use that continuation. The pinned
hashes refer to the archived calculation.

```sh
set -eu
p="$PWD/docs/verification/red/density/time"
python3 -B scripts/cloud_prefix.py "$TIGHT" 33 "$p/fit"
python3 -B scripts/cloud_prefix.py "$FIT" 27 "$p/../matched/fit"
(cd "$FIT" && shasum -a 256 -c "$p/../matched/resumed.sha256" && shasum -a 256 -c "$p/steps30-50.sha256")
python3 -B scripts/red_reversal.py "$FIT" 50 --wave | cmp - "$p/baseline-wave.csv"
python3 -B scripts/red_reversal.py "$TIGHT" 33 --wave | cmp - "$p/refined-wave.csv"
python3 -B scripts/red_reversal.py "$FIT" 27 --refine "$TIGHT" 33 | cmp - "$p/paired.csv"
python3 -B scripts/compare_cloud_states.py --refine-time \
  "$FIT/ck/ck_000000027.h5" "$TIGHT/ck/ck_000000033.h5" | cmp - "$p/fields.csv"
python3 -B test/test_red_profiles.py
```
