# The next optical peak on Run 104

After the shock moved to face 30, face 46 again reached a local
optical maximum. It occurred at step 2313, 27.57 days after the
crossing. Net continuum emission accounted for 49.45 L☉ of the
49.69 L☉ increase across shell 31. Its temperature was 2366 K,
the molecular fraction was 0.820 and the group extinction depth
was 1.010. The outer face had a streaming weight of 0.540.
The controller selected the optical group on 32 of 35 accepted
steps from 2284 to 2318. This extends the [original comparison](../../../README.md)
by one cold peak, with the same luminosity and event definitions.

| Quantity in L☉ | Power |
|---|---:|
| Luminosity at face 46 | 50.7654 |
| Atomic line contribution in shell 31 | 0.2363 |
| Of which Balmer lines | 0.08786 |
| Balmer lines with resolved profiles at fixed populations | −0.001462 |
| Same test with the continuum source set to the Planck function | −0.001494 |

The [shell test](../README.md) again gives weak absorption in this cool
layer. The optical peak is dominated by the continuum even though
Hα has a line-centre depth above 50,000 with the velocity gradient.
Halving the angular, spatial and frequency resolution changes the
Balmer sum by 0.04%. This test cannot exclude a change in the broad
peak from readjustment of the populations or the surrounding material.

To rerun only the shell test, use this directory's power.csv with
the parent report's `--table` command. To rebuild from Run 104,
use the same solver environment, LIT and D as in the
[atomic analysis](../../README.md). The phase search checks the
full ledger and reads the 35 profiles. Only the three states bracketing
the maximum are needed for the storage and exchange check.

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/optical/phase/exchange/shell/next
w=$(mktemp -d)
export PYTHONPATH=test:scripts
python3 -B test/check_optical_phase.py "$RUN104" 2318 "$w/phase" --first 2284
python3 -B - "$RUN104" "$w/input" <<'PY'
from cloud_slice import _copy_interval
from pathlib import Path
import sys
_copy_interval(Path(sys.argv[1]),2312,2314,Path(sys.argv[2]),1862,None)
PY
cmp "$w/input/pin/prefix.sha256" "$d/inputs.sha256"
julia --project="$D" --compiled-modules=existing --startup-file=no -t1 -O2 \
  test/optical_donor.jl --budget "$LIT" "$w/input" "$w/medium" 2312 2314 25 34
julia --project="$D" --compiled-modules=existing --startup-file=no -t1 -O2 \
  test/optical_lines.jl "$LIT" "$w/input" "$w/phase/events.csv" "$w/lines"
python3 -B test/check_optical_exchange.py "$w/input" "$w/medium" "$w/phase/events.csv" "$w/exchange.csv"
python3 -B test/check_optical_lines.py "$w/input" "$w/lines" "$w/exchange.csv" "$w/gradient.csv"
(cd "$w" && shasum -a 256 medium/*.csv lines/*.csv > products.sha256)
python3 -B test/check_balmer_shell.py "$w" "$w" "$w/output"
for x in phase/events.csv phase/periods.csv products.sha256 exchange.csv gradient.csv \
  output/series.csv output/power.csv output/checks.csv; do
  cmp "$w/$x" "$d/${x##*/}"
done
```
