# What forced Run 100 to retry step 1144?

[Run 100](../README.md) lost 591 of 1,406 GMRES iterations to
four rejected attempts in steps 1136–1146. The solver took 672 s
to advance 67,316 s. No step failed the time error test.
The [work record](effort.csv) subtracts the two accepted stages from
the solver total. Steps 1136, 1139, 1144 and 1145 spent 147, 150, 146
and 148 extra iterations respectively. Only step 1144 is traced below.

[Stage breakdown](breakdown.csv) · [Cost](work.csv) · [Second corrections](corrections.csv) ·
[State](profiles.csv) · [Comoving IR](flux.csv) · [Peak changes](peak.csv) ·
[Raw archive](replay.tar.xz) · [Checksums](inputs.sha256)

## How can converged Newton solves still lead to rejection?

Replaying from step 1143 reproduces the entire accepted checkpoint
and all 217 GMRES iterations. The managed run reused one H₂ transfer.
The replay starts with an empty cache and computes all eight.

| Attempt and stage | Coupling calls | Newton iterations | GMRES |
|---|---:|---:|---:|
| Original intermediate | 25 | 28 | 146 |
| Half intermediate | 5 | 8 | 36 |
| Half endpoint | 4 | 7 | 35 |

All 25 inner Newton calls converged on the original intermediate
stage (7,933.87 s). Each failed the independent gas check before
thermal correction. In shells with combined energy equations the check
subtracts all six continuum energy rows from the temperature row. With
H₂ transfer held fixed it requires |Rgas| Δt_stage / (10⁻⁶ Δm cₛ²) ≤ 1
everywhere. Only call 11 passed this check with the first correction.
The alternative excluding IR also failed on the other 24 calls.
The coupling loop exhausted its budget before reaching the endpoint.

On the 24 failed first corrections the worst shell was in 16–19,
at 1.063–5.306 times the limit. At that shell the magnitude of the
group 2 residual (0.7551–11.2 eV) was 0.926–1.032 times the magnitude
of the remaining gas residual. The LW ratio never exceeded 7.22 × 10⁻⁷.
Signed terms can cancel. These ratios locate an equation imbalance
and do not establish the origin of the photons. The accepted half
step had a time error estimate of 0.0854.

## Can a second thermal correction help?

Apply just the [earlier second correction](../../../infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/correction/README.md)
in a diagnostic process. After a failed first correction, recompute
the residual and try another diagonal update within the same Newton
change budget. Keep all physical inputs, the incident CMB, LW transport,
gas tolerance and acceptance tests unchanged. Starting from the same
checkpoint, cover the original proposal of 13,543.960814 s. The managed
calculation reached that clock in three accepted steps, after another
halving at step 1145. The replay labels count local steps. Compare by
both words of the physical clock.

| Schedule | Accepted steps | Retries | GMRES | H₂ transfers | Peak time error | Peak radiation ratio |
|---|---:|---:|---:|---:|---:|---:|
| Managed | 3 | 2 | 490 | 17 | 0.0854 | 0.814 |
| Second correction, full | 1 | 0 | 108 | 6 | 0.3411 | 0.831 |
| Second correction, halves | 2 | 0 | 110 | 11 | 0.0856 | 0.460 |

The radiation ratio sums magnitudes of continuum power residuals over
groups and stages with time integration weights, then divides by
the shell's final radiation energy. Take the maximum over shells and
accepted steps. Group 2 contributes most at the peak in shell 18 on
the full replay. The ratio measures uncancelled equation errors.
It does not estimate the fractional error in the radiation field. A small signed global
imbalance alone cannot certify this solution. Raw records are in
`span/pin/radiation_budget.csv` and each replay's `radiation.csv`.

Only 3 of 27 second corrections on the full proposal passed the
gas test. Unsuccessful corrections were discarded. Compared with the
managed endpoint the largest absolute temperature differences were
0.01732 K for one step and 0.00286 K or less for two. Restarting at
the halfway checkpoint with a fresh workspace reproduced the two-step
endpoint exactly, including HDF5 data. The largest change in mean
gas-frame IR flux between one and two steps occurred at face 33,
1.60 × 10⁴ erg cm⁻² s⁻¹ (2.54 × 10⁻⁵ relative). This is an internal
moment, without pressure work or advection.

The full replay used 78% fewer linear iterations. Wall times include
unequal compilation costs (75.6 s in the first replay) and transfer
caches. This single interval cannot establish a runtime gain or
convergence. Keep the change experimental pending further refinement
of group 2 energy exchange and the [interior flux](../angular/README.md).
The continuous trajectory is unchanged.

The [accepted-stage experiment](exchange/README.md) resolves the
group 2 residual into explicit absorption and atomic line response,
tests a correction to the stored remainders and extends the timestep
comparison to quarters.

## Reproduction

From the verification checkout with Python 3.12, assertions enabled
and the HDF5 tools, extract the raw records and recompute the tables.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/retry
(cd "$d" && shasum -a 256 -c inputs.sha256)
w=$(mktemp -d)
tar -xJf "$d/replay.tar.xz" -C "$w"
h5diff -q "$w/trace/trial-1144.h5" "$w/anchor/ck/ck_000001144.h5"
python3 -B test/check_precision_newton.py --retry "$w/anchor" "$w/trace" "$w/breakdown.csv"
python3 -B - "$w" "$w/effort.csv" <<'PY'
import csv,sys
from pathlib import Path
from cloud_common_time import clock
from cloud_prefix import valid_advance
from compare_projection_window import save
root,out=map(Path,sys.argv[1:])
def read(folder,name):
    with (folder/(name+".csv")).open() as f:
        return list(csv.DictReader(f))
a,b=[read(root,k) for k in ("solver","h2_stages")]
for k in ("solver","h2_stages"):
    assert [s for s in read(root,k) if s["step"]=="1144"]==read(root/"anchor/pin",k)
result=[]
for i,x,tr,end in zip(range(1136,1147),a,b[::2],b[1::2],strict=True):
    assert i==int(x["step"])==int(tr["step"])==int(end["step"])
    assert x["mode"]=="trbdf2" and (tr["stage"],end["stage"])==("midpoint","endpoint")
    if result:
        assert valid_advance(prev,clock(x),float(x["dt_s"]))
    prev=clock(x)
    assert int(x["newton"])==int(tr["newton"])+int(end["newton"])
    used=int(tr["gmres"])+int(end["gmres"])
    assert used<=int(x["gmres"])
    result.append(dict(**x,accepted=used,other=int(x["gmres"])-used))
save(out,result)
PY
python3 -B - "$w" candidate comparison <<'PY'
from pathlib import Path
import sys
from check_precision_defect import report
r=Path(sys.argv[1])
report(r/"span",r/sys.argv[2],r/sys.argv[3],1143,(1,2),span=3)
PY
for x in "$w/comparison/"*.csv; do cmp "$x" "$d/${x##*/}"; done
for name in effort breakdown; do cmp "$w/$name.csv" "$d/$name.csv"; done
```

For a fresh replay use the [original checkout H and v1 tables LIT](../../README.md#reproduction).
The solver is `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` under
Julia 1.12.6. The observer verifies the source of each instrumented
method before loading it in a separate process.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 \
    test/precision_newton.jl "$LIT" "$w/anchor" "$w/fresh" 1144
h5diff -q "$w/fresh/trial-1144.h5" "$w/anchor/ck/ck_000001144.h5"
python3 -B test/check_precision_newton.py --retry "$w/anchor" "$w/fresh" "$w/fresh.csv"
cmp "$w/fresh.csv" "$d/breakdown.csv"
git show 1be8caa9a34a11dd44d23fdb15086545999ac99d:src/solver/ThermalClosure.jl >"$w/ThermalClosure.jl"
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 \
  test/precision_defect.jl --closure "$w/ThermalClosure.jl" --observe --partition \
  "$LIT" "$w/span" "$w/new" 1143 1146 1 2
for f in "$w/candidate/"*/*.h5;do h5diff -q "$f" "$w/new/${f#"$w/candidate/"}";done
```

To capture the inputs directly from a committed Run 100 through
step 1146 or later, set RUN to its managed directory.

```bash
set -eo pipefail
c=$(mktemp -d)
python3 -B scripts/cloud_slice.py "$RUN" 1143 1144 "$c/anchor"
python3 -B scripts/cloud_slice.py "$RUN" 1143 1146 "$c/span"
diff -qr "$c/span" "$w/span"
for name in solver h2_stages; do
    awk -F, 'NR==1||($1>=1136&&$1<=1146)' "$RUN/$name.csv" > "$c/$name.csv"
    cmp "$c/$name.csv" "$w/$name.csv"
done
diff -qr "$c/anchor" "$w/anchor"
```
