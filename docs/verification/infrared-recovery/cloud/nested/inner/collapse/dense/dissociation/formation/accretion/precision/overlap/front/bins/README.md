# Reusing H₂ transmission weights across a Doppler profile

On Run 104 the median time for one H₂ solution fell by **27–30%**
at two sampled checkpoints. The same change had little effect during
protostar formation. All nine output arrays matched bit for bit on
every paired solve. The timings measure the transfer routine alone.
Whole timesteps also include Newton iterations and other work.
The [restart comparison](restart/README.md) tests the optimized sweep
in a managed branch and after a fresh process restores a checkpoint.

## When can a transition reuse its continuum weights?

Let c be the continuum optical depth across this ray segment, α the
signed line coefficient and p the sampled line profile times path
length. The bin loop evaluates t = αp + c. The sampled p lies
between zero and its maximum P, and rounded multiplication and addition
are monotone for either sign of α, with the order reversed for gain.
If αP + c rounds to c, every t is numerically equal to c. Signed zeros
have identical transmission weights. Both endpoint and bin calculations
use the same operation order. The solver tests equality in Float64
and requires a finite continuum depth.

Only the three weights evaluated at t are reused. The line terms in
the source, level response and excess over the continuum still use
the signed αp, even when the rounded total depth conceals it.
The earlier unit-transmission case retains its own optimization of
the population sum. No quadrature, convergence or physical threshold
changed. The H₂ suite passed 2,534 checks including 344 exercising
the new rule. These cover ties on both sides of a power of two,
underflow, gain, cancellation and both formal sweeps.

## Paired measurements

Three pairs per checkpoint followed one untimed warm-up pair. Order
alternated. Each entry gives the median of each implementation's
three times in seconds. Timing variability limits interpretation of
the small differences at step 713.

| Run | Step | Shells | Original | Revised | Reduction |
|---|---:|---:|---:|---:|---:|
| 100 | 1 | 101 | 0.743 | 0.699 | 5.9% |
| 100 | 713 | 101 | 2.387 | 2.366 | 0.9% |
| 101 | 713 | 137 | 6.098 | 5.959 | 2.3% |
| 104 | 2084 | 101 | 3.493 | 2.551 | 27.0% |
| 104 | 2150 | 101 | 3.612 | 2.536 | 29.8% |

The [measurements](timings.csv) use 231 transitions, three population
iterations and a final luminosity sweep in every case. The two solves
allocated identical byte counts within each pair. The [field hashes](fields.csv)
cover the populations, four moments, three losses and face luminosities.
For each pair the code compares all these arrays and checks the populations
against the saved state. The [support counts](support.csv) describe the
velocity quadrature per transition. The directory labels input and trial
both refer to saved Run 104 states.

## What set the timestep?

We extended the [shock history](../README.md) by 100 accepted steps.
The [continuation](attempts.csv) includes every completed time check
at steps 2087–2186. Optical group 2 controlled 58 accepted steps
(36.54 days), H₂ abundance 28 (35.38 days), H⁺ abundance nine
(29.15 days) and temperature five (14.76 days). All 30 H₂ maxima,
including both rejected proposals, fell just outside the starting shock.
All nine H⁺ maxima fell immediately inside. The two rejected
attempts cost 186 of 7,659 GMRES iterations. H₂ transfer runs at
every step, including the optical episode.

## Coupled replay on Run 104

Starting at checkpoint 2080, the candidate reproduced every saved
state through step 2084. The replay checked Julia `isequal` on the
complete state after each accepted step. We excluded step 2081 from
the timing because it compiled code and reconstructed a cold transfer
cache. It computed six transfers where the live run computed five
and reused one.

| Step | Live D (s) | Profiled D (s) | Timed B (s) |
|---|---:|---:|---:|
| 2082 | 77.17 | 80.36 | 65.39 |
| 2083 | 37.48 | 38.84 | 33.49 |
| 2084 | 36.85 | 37.64 | 32.61 |
| Total | 151.50 | 156.85 | 131.49 |

The [candidate](cost.csv) took **13.2% less time** than the
[live solver](original.csv) over 521,031.068 s of physical time.
The [profiled original](../samples.csv) used sampling, which can
add overhead. The candidate timed `advance_step!` with sampling off.
It reported no compilation in those three steps. All three series
had 36 accepted Newton iterations, 364 GMRES iterations, 21 H₂
transfers, three reuses and one error rejection at 2082. The times
include the cost of the failed proposal.

These are three consecutive steps in one accretion regime. The
measurements were taken at different times, with possible differences
in thermal load, scheduling and diagnostics. The replay omits the
managed driver's stage output and error logging. The measured
reduction is a local estimate for this workload. It gives no
speed guarantee for other phases or for a full simulation.

## Build and memory costs

The candidate took 939 s to precompile on this machine with one
precompile task, one image worker and one Julia thread. The compiler
process reached at least 21.3 GB of resident memory in periodic
samples. The separate replay process peaked at 3.23 GB, including
compilation during warm-up. These measurements use decimal GB.
The Julia state occupied 257,080 bytes, the Newton workspace
21,249,732 bytes and the H₂ workspace 2,085,096 bytes. Reducing the
H₂ arithmetic left those three sizes unchanged.

We checked both loaded package images against the SHA-256 values in
the [original](../image.csv) and [candidate](image.csv) logs. The
candidate dylib was 596,732,704 bytes, only 16,448 bytes smaller than
the original. Its Mach-O `__text` section occupied 70,345,440 bytes
and `__data` occupied 519,209,168 bytes. The span from the Julia
`_jl_system_image_data` symbol to the next symbol in address order
accounted for 519,099,976 bytes. This identifies where most of the
on-disk bytes reside. It does not identify which serialized objects
dominate memory during compilation. The separate DWARF file occupied
249,894,672 bytes.

For a short diagnostic run, [existing-cache mode](../../../../../../../../../../../../../../RUNS.md)
avoids a fresh package image build. A long series of replays benefits
from sharing the same installed solver and matching native image.
An image change still requires an independent continuation check.
The timings here exclude the build. The single warm-up step includes
a cold H₂ transfer and brief pauses for the browser checks.


## Reproduction

Use the [parent environment](../README.md) and D at fd831f99.
B is the solver checkout at 90b34bd95d21c8233e516d23824f4ca0f993616b.
Use the managed runs as RUN100, RUN101 and RUN104. Start in the
verification checkout. The archived measurements used Julia 1.12.6
on an Apple M5 Max with one Julia and one BLAS thread. The commands below
set up the same directory labels. Timings are host and load dependent.

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/front/bins
(cd "$d" && shasum -a 256 -c SHA256SUMS)
(cd "$B" && bin/titan test h2)
w=$(mktemp -d)
ln -s "$RUN104" "$w/input"
ln -s "$RUN104" "$w/trial"
ln -s "$RUN100" "$w/cloud101"
ln -s "$RUN101" "$w/cloud137"
julia --startup-file=no --compiled-modules=existing --project="$B" -O2 -t1 \
  scripts/compare_h2_sweeps.jl "$D" "$LIT" "$w/results" 3 \
  "$w/input" 2084 "$w/trial" 2150 "$w/cloud101" 713 "$w/cloud137" 713 "$w/cloud101" 1
cmp "$w/results/fields.csv" "$d/fields.csv"
cmp "$w/results/support.csv" "$d/support.csv"
python3 -B test/check_front_history.py "$RUN104" 1862 2186 "$w/all.csv"
head -238 "$w/all.csv" | cmp - "$d/../attempts.csv"
awk -F, 'NR==1 || $1+0>2086' "$w/all.csv" | cmp - "$d/attempts.csv"
```

For the coupled comparison, use a clean B checkout with its installed
manifest matching D. Start in the verification checkout. Building
the native package image can take several minutes. The replay checks
each full state against its checkpoint before recording a timing.

```sh
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
julia --startup-file=no --project="$B" -O2 -t1 -e 'using Titan'
python3 -B - "$RUN104" "$w/profile" <<'PY'
from cloud_slice import _copy_interval
from pathlib import Path
import sys
_copy_interval(Path(sys.argv[1]),2080,2084,Path(sys.argv[2]),1862,None)
PY
cmp "$w/profile/pin/prefix.sha256" "$d/../profile.sha256"
cmp "$w/profile/pin/solver.csv" "$d/original.csv"
julia --startup-file=no --compiled-modules=existing --project="$B" -O2 -t1 \
  scripts/profile_cloud_steps.jl "$LIT" "$w/profile" "$w/profile/pin/prefix.sha256" \
  "$w/timing" 2081 2084 3.15576e14 --timing
python3 -B - "$w" "$d" <<'PY'
from pathlib import Path
from check_hot_transfer import profile_window
import sys
w,d=map(Path,sys.argv[1:])
for folder in (w/"timing",d):
    rows=list(profile_window(w/"profile",folder,2081,2084,sample=False,leg_lines=()))
    assert not any(float(r["compile_s"]) for r in rows)
    print(sum(float(r["wall_s"]) for r in rows))
PY
```

On macOS, identify the file in the Julia cache by the image log
and verify its digest with `shasum -a 256`. Use `size -m` for section
lengths, `nm -n` for symbol addresses and `stat -f %z` for file sizes.
The exact binary digest and elapsed time can vary between builds.
