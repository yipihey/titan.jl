# Reusing H₂ transmission weights across a Doppler profile

On Run 104 the median time for one H₂ solution fell by **27–30%**
at two sampled checkpoints. The same change had little effect during
protostar formation. All nine output arrays matched bit for bit on
every paired solve. The timings measure the transfer routine alone.
Whole timesteps also include Newton iterations and other work.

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
