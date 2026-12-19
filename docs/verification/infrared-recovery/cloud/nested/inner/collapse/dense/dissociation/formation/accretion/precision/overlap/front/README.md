# H₂ and ionization on opposite sides of the accretion shock

The location of the largest chemical timestep estimate tracks the
candidate shock. Run 104 steps 1863–2086 cover 224 accepted steps on
101 Eulerian shells. There were 13 accuracy retries and no Newton
rejections. Across 237 [attempts](attempts.csv), all 97 accepted
H₂ peaks and all nine rejected H₂ peaks were in the first shell
outside the starting shock. All 44 accepted H⁺ peaks were immediately
inside it. The shock finder selected three different grid faces.

The 13 rejected attempts used 1,108 of 19,144 GMRES iterations
(5.79%). H₂ curvature accounted for 797 rejected iterations, optical
radiation for 134 and velocity for 177. For this window the accepted
stage counts sum to the reported Newton work and there was at most one
discarded estimate per step. The checker rejects other histories.
The sampling study below distinguishes line transfer cost from work
inside the gas solver.

## A repeated step with the same initial data

At 2072 the proposed 180,690.717 s gave a normalized H₂ estimate of
1.2503 in shell 29, above the configured limit of 1.2. Titan accepted
126,483.502 s on retry. Both estimates use log(x + 0.05) with
x = 2 n(H₂)/n(H nuclei). The [log coordinate](proposals.csv) accounts
for −0.16537 of the rejected signed score. The remaining −1.08492
comes from the intermediate abundance departing from linear change.
No intermediate state of the rejected attempt was used for a flux
budget.

Each [refinement](totals.csv) started at checkpoint 2071 and reached
the identical two-word clock at 2072. The free control reproduced
the state and controller including the retry. The other runs used
bounded substeps and had no retries. All retained every physics
option. The controls start with a cold H₂ cache, so the free replay
made 12 transfers compared with 11 live transfers and one reuse.

| Substeps | GMRES | Maximum score | Inflow at 19.1598 R☉ (M☉/yr) | Sum of absolute energy imbalances (erg) |
|---:|---:|---:|---:|---:|
| 1 | 158 | 0.57952 | 0.06970535 | 6.49 × 10³³ |
| 2 | 116 | 0.15600 | 0.06970898 | 5.88 × 10³⁴ |
| 4 | 220 | 0.04018 | 0.06970988 | 1.17 × 10³⁵ |
| 8 | 423 | 0.01018 | 0.06971010 | 1.56 × 10³⁵ |

Successive inflow differences fall by factors of 4.03 and 4.03.
Maximum differences between the one and eight step endpoints across
all shells were 0.04988 K, 9.85 × 10⁻⁶ in x and 12.74 cm/s.
The peak score falls nearly fourfold per halving, while absolute
energy imbalance grows to 5.33 × 10⁻⁷ of integrated flux work.
See the [independent storage tests](../photosphere/transport/ledger/README.md).
One step cannot establish the long-term error, resolve a shock
within a cell or demonstrate spatial convergence.

## Why the score rises

[Conservative stage accounting](../../curvature/README.md) removes
mass flow at the same abundance used in reconstruction. For each
accepted substep we compute a budget up to the TR state and a second
budget over the full TR-BDF2 update. If γ = 2 − √2, each term
contributes its TR change minus γ times its full change to the
intermediate displacement. Multiplying by the secant slope of the
logarithm between the linear and actual intermediate values and
by −weight/(3 γ rtol) partitions the signed score. The zero
displacement limit uses the derivative. The terms are coupled, so
this identity does not predict how a different rate would change
the score.

| Shell 29 term | [Change in x](intervals.csv), one step | [Signed score](curvature.csv) |
|---|---:|---:|
| Chemistry | −0.268240 | −1.182795 |
| Bulk flow | +0.263847 | +0.667807 |
| Mixing | −0.004517 | +0.011360 |
| Species residual | +3.21 × 10⁻¹⁰ | +0.000014 |
| Log coordinate | — | −0.075906 |
| Total | −0.008910 | −0.579520 |

Advection replenished 98.4% of net chemical loss. Mixing supplied 50.7%
of the actual decline. The signed LW contribution was −3.97 × 10⁻¹⁴
in x. [Individual budgets](budgets.csv) sum to the interval changes.
The channel columns subdivide chemistry. Formation and dissociation
are the two positive gross components of the neutral pair. Do not add
them again. Their difference in shell 29 is +41.14, opposed by −41.36
from HD exchange. Recomputing the gross products at 256-bit precision
changes the neutral contribution by less than 10⁻⁹ on the control
(native minus recomputed in neutral_roundoff). This probes arithmetic
at fixed state and coefficients. The code adds logs before the
exponential to protect its range. Separately rounded gross products
cannot be used to validate that evaluation to a few ulps of their sum.
The audit verifies its actual Float64 order and checks all three
high-precision products independently using decimal arithmetic.

**Important limitation.** In shell 27 the integrated H₂ residual
is −7.58 × 10⁻⁶ on the control and +1.32 × 10⁻⁶ with eight substeps.
Both exceed the absolute change of about 4.35 × 10⁻⁸. The sign of
the small inferred chemical contribution there is unreliable.
In shell 28 the control residual also exceeds the net change.
The [six-species conditioning test](conditioning/README.md) measures
the local chemical response, temperature sensitivity and the source
required by the discrete balance at all four resolutions.

## HD exchange inconsistency at the shock

We repeated the [closed D, D⁺, HD reservoir calculation](../../../../../ions/README.md)
at all 180 [sampled stages and shells](cycles.csv), using the existing
rates. The test holds H, H⁺, H₂, temperature and collider factor fixed.
It omits other paths and transport. In shell 29 at 2,949–2,957 K,
the HD/D ratios implied by neutral and ion exchange differ by a
factor of 2.522–2.526. The neutral ratio is 3.949–3.955 times the
one implied by Titan's association constants. The ion ratio is
1.566 times that value.

The closed subsystem gives a net exchange toward HD within 0.17%
of the observed 4.84–5.12 × 10¹² molecules cm⁻³ s⁻¹. Imposing the
association ratio on both exchange paths **in this algebraic test
only** changes the stationary share of D nuclei in HD from 62.9–63.6%
to 30.0–30.7%. The exchange then reverses to about −1.5 × 10⁸
molecules cm⁻³ s⁻¹. These are net HD production rates from exchange
alone, offset by other channels at stationarity. The subsystem
cannot select the correct rates or quantify a coupled change of
temperature or accretion. No rates were changed in the calculation.

## Successful steps and the retry

The [whole-step profile](samples.csv) starts at checkpoint 2080.
After warming on 2081 it reproduced steps 2082–2084 exactly, including
the retry at 2082. The sample interval requested was 10 ms. Counts are
inclusive within the stepper. The Jacobian product is part of Newton,
and population and final sweeps are part of line transfer.

| Measurement | Step 2082 with retry | Steps 2083–2084 without retry |
|---|---:|---:|
| Profiled solver time (s) | 80.36 | 76.48 |
| GMRES iterations | 186 | 178 |
| H₂ transfers | 11 | 10 |
| Recorded stepper samples | 5,266 | 4,985 |
| Newton solve | 47.2% | 49.9% |
| Jacobian products | 33.1% | 35.6% |
| H₂ solve | 47.2% | 44.7% |
| Final ray sweep | 20.5% | 19.5% |

The 521,031 physical seconds took 156.85 profiled seconds on this
machine. The stored Julia state used 257,080 bytes, Newton workspace
21,249,732 bytes and line workspace 2,085,096 bytes. The entire
process reached 3.10 GB peak RSS including compilation. Warm advances
allocated 1.52 GB cumulatively. Allocations are distinct from live
memory. The small state size does not account for the process footprint.
The sample is short and depends on machine load. The final ray sweep
produces the luminosity differences and continuum absorption needed for
the material solve and its closure test.

The [paired line transfer comparison](bins/README.md) tests exact
reuse of continuum weights during both sweeps and extends the
timestep analysis to step 2186.

The [upstream work analysis](upstream/README.md) follows a cold shell
over steps 2185–2199 and checks its response to the mass flux formula.

## Reproduce

Set D to a clean checkout of `fd831f992e68da368b9c986de41b22e928c1544f`,
RUN104 to the managed run and LIT to its original H₂ data. Use the
verification checkout, Julia 1.12.6, Python 3.12 and HDF5 tools.
[Image identity](image.csv) records the native package image on
this machine. Raw timings and sample counts are host dependent.

```sh
set -eu
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/front
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c checksums.sha256)
python3 -B -m unittest test_front_h2 test_hot_transfer test_ion_cycle test_cloud_resume test_cloud_lineage test_explorer_server
python3 -B test/check_front_history.py "$RUN104" 1862 2086 "$w/attempts.csv"
cmp "$w/attempts.csv" "$d/attempts.csv"
python3 -B - "$RUN104" "$w" <<'PY'
from cloud_slice import _copy_interval
from cloud_prefix import collect
from pathlib import Path
import sys
root,w = map(Path,sys.argv[1:])
(w/"history").mkdir()
for k,data in collect(root,2086,start=1862).items():
    (w/"history"/k).write_bytes(data)
_copy_interval(root,2071,2072,w/"input",1862,None)
_copy_interval(root,2080,2084,w/"profile",1862,None)
PY
cmp "$w/input/pin/prefix.sha256" "$d/inputs.sha256"
cmp "$w/profile/pin/prefix.sha256" "$d/profile.sha256"
(cd "$w/history" && shasum -a 256 *.csv prefix.sha256) | cmp - "$d/history.sha256"
(cd "$w/input/pin" && shasum -a 256 *.csv) | cmp - "$d/ledgers.sha256"
julia --startup-file=no --compiled-modules=existing --project="$D" -O2 -t1 \
  test/shock_transport_window.jl "$LIT" "$w/input" "$w/held" 2071 1 2 4 8
julia --startup-file=no --compiled-modules=existing --project="$D" -O2 -t1 \
  test/front_h2.jl "$LIT" "$w/input" "$w/held" "$w/channels.csv" 2071 27 32 1 2 4 8
python3 -B test/check_front_h2.py "$w/input" "$w/held" "$w/channels.csv" "$w/results" 2071 27 32 1 2 4 8
for f in "$w"/results/*.csv; do cmp "$f" "$d/$(basename "$f")"; done
julia --startup-file=no --compiled-modules=existing --project="$D" -O2 -t1 \
  scripts/profile_cloud_steps.jl "$LIT" "$w/profile" "$w/profile/pin/prefix.sha256" "$w/steps" 2081 2084 3.15576e14
python3 -B - "$w" <<'PY'
from check_hot_transfer import profile_window
from compare_projection_window import save
from pathlib import Path
import sys
w=Path(sys.argv[1])
save(w/"samples.csv",profile_window(w/"profile",w/"steps",2081,2084,sample=True,leg_lines=("155","157")))
PY
```

For the explorer, serve Run 104 using `python3 -I -B bin/titan explore "$RUN104"`
and set VIEWER_URL to the printed loopback URL. With Playwright and
Chromium installed, run the following in the same environment.

```sh
node test/explorer_curvature.cjs "$VIEWER_URL" "$w/history/step_errors.csv" "$w/attempts.csv"
```

At width 375 the Curvature CSV matched the 237 estimates, the shock
locations from full-precision radii and the shell offsets. Shell numbers
start at one. Offset 0 is the shell ending at the starting shock,
+1 the next shell outward. Missing, nonconsecutive, changed or ambiguous
grids leave the offset blank. Face variables have no shell offset.

The local supplements below were extracted separately, compared with
the originals and used to regenerate the numerical tables. The profile
archive names its input directory input. Only the original managed
checkpoints can advance the live trajectory. TR files are intermediate
stages for analysis.

* `front-2072.tar.xz` has 5,697,784 bytes and SHA-256
  `6c52fde60507cca43b44b8388e248dacf3247a7232e3ba55677ba919eca488e5`.
* `profile-2084.tar.xz` has 1,206,208 bytes and SHA-256
  `136711e3d5d4fa780e1cecdd5a2bae52c971b3c9551c0c6198a4a1beabfeaba9`.

## Can the final H₂ sweep reuse the population sweep shortcut?

We tested the existing whole-profile condition on the final sweep
using an [isolated patch](weights.patch). It reuses the same three
weights only when every signed optical depth in that profile qualifies
for the solver's existing unit limit. All luminosity and continuum
calculations still run. After warmup we alternated the two codes in
[four pairs per state](weights.csv). The same 231 lines, 101 rays,
571 or 575 frequency bins and three population iterations were used
in each pair. All nine result arrays matched bit for bit and each
transfer allocated 2,786,832 bytes. The median time saving was −0.06%
at 2072 and +1.38% at 2084. The eight individual savings ranged from
−2.63% to +3.93%. These data give no reliable case for deploying the
extra specialization. The patch remains an experiment only.

To repeat the test after creating the two input slices above, run
from the verification checkout with the same variables.

```sh
mkdir "$w/trial"
git -C "$D" archive HEAD src/kinetics/H2Lines.jl src/kinetics/H2Formal.jl src/kinetics/H2Material.jl | tar -xf - -C "$w/trial"
patch -s -d "$w/trial" -p1 < "$d/weights.patch"
julia --startup-file=no --compiled-modules=existing --project="$D" -O2 -t1 \
  scripts/compare_h2_sweeps.jl --candidate "$w/trial" "$LIT" "$w/weights" 4 \
  "$w/input" 2072 "$w/profile" 2084
```
