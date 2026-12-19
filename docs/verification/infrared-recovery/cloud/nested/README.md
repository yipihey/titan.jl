# Matching two independent z = 19 starts

The [graded transport comparison](graded/README.md) follows two
101-shell starts at the same central hydrogen densities. The
[fine-grid diagnostic](pulse/onset/transport/README.md) checks the
cold shell and signed H₂ exchange on both solver revisions.

[Shared faces](shared.csv) · [Shell integrals](shells.csv) · [Totals](totals.csv)
· [Initial histories and provenance](start.tar.xz)

## Does a CMB floor matter during collapse?

The [101-shell history](cmb.csv) covers every saved endpoint from
step 0 through 1024 (4.35428 Myr) of [Run 100](../../../accretion-cost/README.md).
Each row includes the checkpoint SHA-256. None of the 103,525 shell
samples has gas colder than 54.5 K or angle-averaged IR energy below
the incident bath. The coolest gas reaches
104.503 K at step 159. Sum both words of the stored IR energy when
subtracting the background. At step 1 the edge excess is just
2.62 × 10⁻²¹ of the bath. By step 1024 it is 9.24 × 10⁻¹².
An energy floor there would be inactive. This test cannot exclude deficits in individual
directions or during Newton iterations. The separate [Run 99 boundary
replay](../transfer/precision/ledger/storage/run99/boundary/through1308/mass/edge/README.md)
measures net flux directly.

Use the cloud101 run below through at least step 1024. The small start
archive covers only the beginning. The history can be checked while
later steps are still being written.

```bash
w=$(mktemp -d)
PYTHONPATH=test:scripts python3 -B test/check_cmb_history.py "$out/cloud101" 1024 "$w/cmb.csv"
cmp "$w/cmb.csv" docs/verification/infrared-recovery/cloud/nested/cmb.csv
```

## Grids and initial conditions

Both clouds start at the origin with a static halo and a 20,000 solar
mass gas inventory. The 202-shell run divides the central sphere into
two equal radial intervals and divides the other 100 shells logarithmically.
All 102 original faces are retained. Both use the Run 99 precision options
from the start, including density and radiation remainders.

The pressure fit selects the first face enclosing the requested mass
before any redistribution. Asking for 72.48364088190752 solar masses
on both meshes moved the match from shell 84 (1.075166 pc, 126.800
solar masses) to shell 167 (0.944866 pc, 94.695 solar masses).
I interrupted that fine trial after step 5. The archive retains its
first six states as a negative control. The replacement asks for the
coarse face's actual mass on the fine grid. It matches at shell 168.
The exterior masses and velocities at common faces now agree exactly,
and the interior profiles are fitted independently.

| Initial quantity | 101 | 202 matched |
|---|---:|---:|
| Central density (g cm⁻³) | 3.40807 × 10⁻²¹ | 3.42254 × 10⁻²¹ |
| Central temperature (K) | 174.824 | 174.824 |
| Pressure moment / gravity magnitude | 0.73423 | 0.76957 |
| Net moment / gravity magnitude | −0.30656 | −0.27174 |

The moments sum radius times force through the fit radius with each
shell's mass divided equally between its faces. The largest initial
speed difference on a shared face is 69.48 cm s⁻¹. After subtracting
these initial offsets the largest velocity-change difference at step
12 is 0.171 cm s⁻¹. Both clocks read 514985351.5625 s. The accumulated
H₂ escape differs by 0.257% relative to the coarse result. This short
interval tests initialization and comparison at identical times. It is
too early to assess collapse or shock convergence.

The [later cold shell](pulse/README.md) crosses the CMB temperature on
the finer grid while convective transport heats its outer neighbour.
The [137-shell comparison](inner/README.md) retains the original exterior
while bisecting the inner 36 shells through the infrared transition.

## Reproduction

In Bash in the verification checkout, with Python 3.12 and HDF5 tools

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
g=docs/verification/infrared-recovery/cloud/nested
(cd "$g" && shasum -a 256 -c inputs.sha256)
w=$(mktemp -d)
tar -xJf "$g/start.tar.xz" -C "$w"
python3 -B test/check_supported_grid.py "$w/start/cloud101" 12 "$w/start/matched202" 12 "$w/out" --history
for f in shared shells totals; do cmp "$g/$f.csv" "$w/out/$f.csv"; done
python3 -B - "$w/start" <<'PY'
from pathlib import Path
from check_supported_grid import support_pair
import sys
p=Path(sys.argv[1])
try:
    support_pair(p/"cloud101",0,p/"cloud202",0)
except ValueError as err:
    assert str(err)=="Pressure fit moved to a different physical radius"
else:
    raise AssertionError("Mismatched pressure fits accepted")
PY
```

Use the [branch environment](../transfer/precision/ledger/retry/span/branch/README.md#reproduce)
for new launches. Set T to the clean d8a19c71 checkout and LIT to the
verified v1 tables. The archive contains the original arguments in
each provenance file. These are two separate calculations.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
out=$(mktemp -d)
cd "$T"
start_cloud() {
    bin/titan run z19 --cloud-msun 20000 --nz "$1" --core-cells "$2" --inner-rsun 0.02316917068133499 \
        --rtol 0.0003125 --compatible-gravity-work --cia --matched-ir \
        --support-msun "$3" --h2-iteration secant --precond-lw \
        --correct-thermal-groups --existing-cache --h2-tables "$LIT" --out "$out/$4" \
        --every 1 --snap 1 --steps 1200 --wall 28800 --until 3.15576e14 \
        --h2-spectrum racppk --reconstruct-ir --compensated-density --compensated-exchange
}
start_cloud 101 1 72.48364088190752 cloud101
start_cloud 202 2 126.79960170393508 matched202
```
