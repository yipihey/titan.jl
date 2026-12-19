# Where does the fine-grid cooling difference begin?

The [later comparison](transport/README.md) follows the revised
solver through the inversion and the 54.5 K crossing. It separates
the enthalpy flux, H₂ exchange and temperature sensitivity.

## New solver at matched times

[Grid histories](shared.csv.xz) · [Shell integrals](shells.csv.xz) · [Totals](totals.csv)

Solver 471c4992 starts the [101-shell cloud](../../inner/collapse/dense/dissociation/formation/accretion/precision/overlap/front/retry/material/origin/restart/README.md)
and the matched 202-shell cloud at z = 19. Both have 20,000 solar
masses of gas, the same static halo and the same 102 original faces.
The interiors are fitted independently through the face at 1.075166 pc.
The solver revision and options agree across grids. Both time words
agree at all 13 snapshots through 514,985,351.5625 s. The largest
difference in velocity **change** at a shared fitted face is 0.171 cm/s.

The integrated H₂ escape increases by 0.25712% on the finer grid.
At the endpoint, sum both child luminosities before subtracting their
parent's luminosity. The table gives sums over these differences in
erg/s. Taking the absolute value before summation exposes cancellation.

| Coarse shells | Signed sum | Sum of magnitudes |
|---|---:|---:|
| 1–84 | +6.32637 × 10²⁸ | 6.32637 × 10²⁸ |
| 85–101 | +1.91729 × 10³⁰ | 8.50768 × 10³⁰ |
| All | +1.98055 × 10³⁰ | 8.57094 × 10³⁰ |

The sum of magnitudes is 1.113% of the coarse luminosity. The
exterior contributes 99.26% of it. Shell 94 contributes the largest
individual difference, −2.765 × 10³⁰ erg/s. Its mass-weighted
temperature changes from 725.06 to 715.39 K. Shells 99 and 90
contribute +1.340 and +1.233 × 10³⁰ erg/s respectively. The
[older solver](../../README.md) gives the same three leading shells
and signs. This locates the early discrepancy. The two grids sample
different temperature and density profiles and this comparison alone
cannot assign the discrepancy to line transfer.

## Before the cold shell in the older calculation

The [pressure comparison](pressure.md) separates the effect of the
uniform radiation background from that of the adiabatic index.

The following measurements use the archived [failed refinement](../README.md)
with solver d8a19c71. At each saved time find the connected run of
faces containing face 136 with positive driving contribution to the
linear density deficit, before eddy losses. Independently find the
connected run with density increasing outwards at the same face.
Equal Float32 log densities leave the ordering unresolved and end a
run. The minimum convective heating rate scans **all** 168 fitted
shells, including those far from face 136. H₂ loss is evaluated in
the shell with that minimum. Rates are instantaneous in erg g⁻¹ s⁻¹.

| Step | Positive drive | Density rising | Shell | Convective heat | H₂ loss |
|---:|---|---|---:|---:|---:|
| 53 | 59–147 | 118–147 | 143 | −3.57 × 10⁻⁵ | 4.65 × 10⁻⁵ |
| 59 | 129–146 | 130–146 | 140 | −0.00328 | 3.81 × 10⁻⁵ |
| 60 | none at 136 | none at 136 | 140 | −0.00410 | 3.66 × 10⁻⁵ |
| 70 | 136–139 | 136–139 | 137 | −0.0364 | 2.80 × 10⁻⁵ |
| 77 | 136–138 | 136–138 | 136 | −0.0487 | 3.00 × 10⁻⁵ |
| 83 | 136–137 | 136–137 | 136 | −0.148 | 1.68 × 10⁻⁵ |

Drive at face 136 first becomes positive at step 53, turns negative
at 60 and returns positive at 70. By step 77 shell 136 has the
largest convective loss in the fitted region. At 83 its gas is colder
than shell 137 again while the outward flux continues. The coarse
face 68 shows no positive drive in its 52 saved states. The coarse
time intervals are much wider. The location of a minimum can change
between shells without following a fluid parcel. Neither the speed
of a wave nor the cause of the initial inversion follows from this scan.

## Reproduction

Use Python 3.12 and HDF5 tools in the verification checkout. Run the
linked 101-shell startup first with the same F, LIT and scratch w.
Use a single Julia thread and set each numerical library to one thread.
The fine run below can stop at 12 for this comparison. The longer
diagnostic used 130 as its step limit and 8.502 × 10¹² s as its time limit.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
g=docs/verification/infrared-recovery/cloud/nested/pulse/onset
(cd "$g" && shasum -a 256 -c SHA256SUMS)
"$F/bin/titan" run z19 --cloud-msun 20000 --nz 202 --core-cells 2 \
  --inner-rsun 0.02316917068133499 --rtol 0.0003125 --compatible-gravity-work \
  --cia --matched-ir --support-msun 126.79960170393508 --h2-iteration secant \
  --precond-lw --correct-thermal-groups --existing-cache --h2-tables "$LIT" \
  --out "$w/mesh202" --every 1 --snap 1 --steps 12 --wall 5400 --until 8.502e12 \
  --h2-spectrum racppk --reconstruct-ir --compensated-density \
  --compensated-exchange --compensated-atomic-lines
python3 -B test/check_supported_grid.py "$w/managed/direct" 12 "$w/mesh202" 12 "$w/grids" --history
cmp "$g/totals.csv" "$w/grids/totals.csv"
for f in shared shells; do xz -dc "$g/$f.csv.xz" |cmp - "$w/grids/$f.csv"; done
python3 -B -m unittest test_nested_pulse
python3 -B test/check_nested_pulse.py "$w/mesh202" "$w/early.csv" --monitor 136 12
```

For a running diagnostic replace 12 in the monitor command by the
last committed step and use a fresh output name. The monitor checks
the step sequence and two-part clocks. A live scan assumes trusted
local files. For the historical result run the parent directory's
archive verification first and use its extracted review directory.

```bash
python3 -B - "$w/review" <<'PY'
from pathlib import Path
import sys
from check_nested_pulse import history
for run,last,face,edge in (("matched202",133,136,168),("cloud101",51,68,84)):
    rows=list(history(Path(sys.argv[1])/run,last,face,core=edge))
    print(run,[r["step"] for r in rows if r["drive"]>0])
    for r in rows:
        if r["step"] in (53,59,60,70,77,83):
            print(r["step"],r["drive_first"],r["drive_last"],r["rise_first"],
                  r["rise_last"],r["peak_shell"],r["peak_heat"],r["peak_h2_loss"])
PY
```
