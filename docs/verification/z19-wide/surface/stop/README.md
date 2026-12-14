# Run 56 at its wall time limit

The [status](status.toml) records a budget stop at step 365.
The supervisor released the writer lock. The [last checkpoint](latest.toml) belongs
to solver `6bb989bc`. The [archive](archive.sha256) contains all
366 checkpoints, frames, input files, solver sources and logs. A
fresh extraction matched the run directory byte for byte. This is
a diagnostic control. Do not continue it as the stellar trajectory.

## What the surface flag measured

The elapsed age is 4.35452684 Myr. Only 379,572.59 seconds (4.39 days)
separate the first positive flag and the end of this run. During
those days the flag is positive at 63 of 137 sampled states. The
[seven sequences](episodes.csv) use consecutive accepted steps.
The span measures the time from first to last positive sample.
The bracket measures the time between the adjacent negative samples,
if both exist. Neither measures uninterrupted physical persistence.
The final sequence has just one point and no right bracket.

Combine the [first 31 samples](../surface.csv) with the [remaining
110](surface.csv). One flagged state lacks a contiguous Mach 0.1
core. Of the 62 others, 53 have at least one core face where the
absolute static force mismatch exceeds local gravity. The median
of the 62 per-state maxima is 7.40. This ratio is sensitive to
weak central gravity. See the [force definition](../README.md#radiation-momentum)
and the [infrared force trial](../momentum/README.md) for the numerical problem.
At the last sample the estimated surface encloses 0.004296 M☉ and
the slow core encloses only 2.785e−7 M☉. Neither is a reliable stellar mass.

## Last 110 intervals

* The [cost](cost.csv) for steps 256–365 was 1,976.92 solver seconds
  for 239,392.94 simulated seconds. Ten steps required retries.
  Peak resident memory of the resumed process was 6.05 GiB for
  100 shells, including compilation. The archive occupies 88,489,498 bytes.
* The [energy ledger](conservation.csv) gives a signed imbalance
  of −6.545e39 erg. All 110 residuals are negative, summing to
  −1.215% of the outward boundary term (5.386e41 erg including lines).
  Normalizing by the large stored energy hides the scale of this error.
* The [central and cooling audit](core.csv) uses saved net H₂ line
  loss per volume times checkpoint shell mass over density, with
  heating excluded from the fraction. Shell 53 leads at every step,
  accounting for 10.37% of positive loss. The largest absolute central
  temperature difference from shell 2 is 165.49 K at 295, with the
  centre cooler. The maximum saved turbulent to gas pressure ratio
  over all shells and these steps is 0.001243.
* The [phone layout replay](../../../../../test/explorer_surface.cjs)
  over the live Funnel returned 366 frames. It matched the surface
  export and 13,536 force values at frame precision across all
  141 steps from 225 to 365.

## Reproduce

Use the [solver and environment](../../README.md) for Run 56.
Set ARCHIVES to the directory holding the named archive. Use the
previously checked `$check/through-255` from the [surface audit](../README.md#repeat).
Use a private temporary directory for the extraction. URL is the
authorized explorer base with its trailing slash.

```sh
set -eu
s=docs/verification/z19-wide/surface/stop
record="$PWD/$s/archive.sha256"
(cd "$ARCHIVES" && shasum -a 256 -c "$record")
tmp=$(mktemp -d)
tar -xzf "$ARCHIVES/z19-time-wide-6bb989bc-step-365.tar.gz" -C "$tmp"
RUN="$tmp/z19-time-wide"
p="$tmp/data"
q="$tmp/surface"
cmp "$RUN/status.toml" "$s/status.toml"
cmp "$RUN/latest.toml" "$s/latest.toml"
python3 -B scripts/cloud_prefix.py "$RUN" 365 "$p" --extend
cat "$check/through-255/prefix.sha256" "$s/prefix.sha256" | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_cost.py "$p" 0 23 229 255 365 | cmp - "$s/cost.csv"
python3 -B scripts/red_reversal.py "$RUN" 365 --core --z19 --report-origin > "$p/core.csv"
for f in diagnostics solver conservation radiation_budget h2_stages core
do
  awk -F, 'NR==1||$1>=256' "$p/$f.csv" | cmp - "$s/$f.csv"
done
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_surface.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$q" 225 365 24
python3 -B test/check_cloud_surface.py "$q" "$p/diagnostics.csv" > "$q/changes.csv"
for f in surface changes
do
  awk -F, 'NR==1||$1>=256' "$q/$f.csv" | cmp - "$s/$f.csv"
done
python3 -B scripts/cloud_surface_episodes.py "$q/surface.csv" | cmp - "$s/episodes.csv"
node test/explorer_surface.cjs "${URL}?run=run56" "$q/surface.csv"
```
