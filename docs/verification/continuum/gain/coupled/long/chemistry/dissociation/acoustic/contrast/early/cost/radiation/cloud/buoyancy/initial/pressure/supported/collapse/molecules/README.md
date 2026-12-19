# Run 39 enters the three-body formation regime

The [pressure-fit experiment](../../) continues from step 105 with the
original convection, H⁻ rates and line transfer. The [run record](../../reference/)
has been verified through step 147, including 148 checkpoint digests.
This is an initial profile sensitivity experiment. There is no confirmed
protostar at this point.

## Where do molecules come from?

The signed neutral reaction channel first exceeds the H⁻ channel
[at the centre](central.csv) between steps 78 and 79. The crossing
occurs between steps 105 and 106 when [summed over the cloud](all.csv)
with physical shell volumes. These statements compare the two
instantaneous chemical rates at steps 1–147. Neither ratio measures
the fraction of molecules ever formed by a given process.

| Step | Age (Myr) | Central H nuclei (cm⁻³) | Central T (K) | Central H fraction in H₂ | Neutral / net at centre | Neutral / net in cloud |
|---|---:|---:|---:|---:|---:|---:|
| 105 | 4.33664 | 2.018e8 | 602.51 | 0.003577 | 95.38% | 45.34% |
| 106 | 4.33823 | 2.588e8 | 622.94 | 0.004077 | 96.27% | 52.50% |
| 147 | 4.34504 | 5.823e9 | 751.22 | 0.070558 | 99.84% | 97.60% |

At step 147 the central neutral rate is 0.01173125 molecules cm⁻³ s⁻¹.
Over steps 105–147 it agrees with the [independent three-body forward
calculation](../../../../../../../../../../../../../README.md) within 4.80e−8 relative.
This checks the implemented coefficients where reverse reactions are
small. The alternative forward estimate in abn_forward gives only
0.00089678 at the same final state. The choice of rates is a significant
physical uncertainty. The simulation has not used the alternative.

The [central abundance terms](sources.csv) give an instantaneous
chemical timescale of 554 yr at step 147. At every sampled endpoint
from 105 through 147, the magnitude of the advection term is at most
6.31e−5 times local chemistry and the mixing term is at most 7.11e−17
times local chemistry. Integrating the total rate with endpoint
trapezoids over these 8408 yr gives a change of +0.0669961, versus
+0.0669808 from the checkpoints. Trapezoids are a sampling check.
They cannot recover the internal integrator stages.

The [central profile](centre.csv) gives net H₂ line cooling of 8.50
erg g⁻¹ s⁻¹ at step 147. The centre and the first [density maximum](peak.csv)
differ by about 0.0004 K at saved precision. The peak can move when
neighbouring Float32 densities tie. The central convection term never
exceeds 7.36e−7 of net H₂ cooling in magnitude over steps 105–147.
This is distinct from the earlier unstable original-profile case.

## Resolution and cost

The largest ratio of step duration to the instantaneous chemical
timescale in these 43 profiles is 0.2364 at step 108. The [step 108
refinement](refinement/) finds 0.708% more central H₂ in the original
step than in eight subdivisions. The [previous step 99 test](../refinement/)
precedes this transition. The [conservation ledger](../../reference/conservation.csv)
gives 1.143e46 erg of escaped H₂ energy, +4.307e42 erg signed imbalance
and 4.557e42 erg summed absolute imbalance for advances 106–147.

These [42 advances](cost.csv) used 2861 s of solver time including
380 s for the first advance after restart. They required 255 line
transfer calls, 29,486 GMRES iterations and 13 Newton retries. The
12 advances with retries account for 1449 s. Recorded solver time
excludes output and includes concurrent laptop activity. Increasing
iteration cost as the core contracts remains a limitation.

## Reproduction

Resume the [step 105 history](../) with solver 26e42dd and the original
table directory. Preserve the same Julia 1.12.6 single-thread runtime.

```sh
bin/titan resume "$RUN" --h2-tables "$TABLES" --every 1 --snap 1 \
    --steps 512 --until 157788000000000 --wall 14400
```

From the analysis checkout set HERE to this directory and VIEW to
the explorer URL with Run 39 selected. Commands check the archived
prefix of the same local run. Timing and checkpoint digests are
specific to that archive.

```sh
set -e
ref="$HERE/../../reference"
python3 -B scripts/cloud_prefix.py --at-least "$RUN" 147 "$ref"
python3 -B scripts/cloud_chemistry.py "$RUN" 1 147 | cmp - "$HERE/central.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 1 147 --zone integrated | cmp - "$HERE/all.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 105 147 --zone peak | cmp - "$HERE/peak.csv"
python3 -B scripts/cloud_central_h2.py "$RUN" --profiles 105 147 | cmp - "$HERE/sources.csv"
python3 -B scripts/cloud_centre.py "$RUN" 105 147 | cmp - "$HERE/centre.csv"
python3 -B scripts/cloud_cost.py "$ref" 105 106 120 140 147 | cmp - "$HERE/cost.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 105 147 > "$OUT/chem.csv"
node test/explorer_h2_tracks.cjs "$VIEW" "$OUT/chem.csv" "$HERE/peak.csv"
```

OUT is a separate scratch directory. The 375-pixel browser test
matched 430 history values across 43 steps, five fields and two sites
using the explorer's CSV export. Use the H nuclei density track for
the table above. The separate logn_c track reports log₁₀(ρ_c/m_H).
