# What does the coarse grid see at the same physical time?

The coldest shell in Run 65 is **inside** Run 63 shell 70.
The interface at which the largest temperature jump occurs in
that pair does not exist on the original mesh. Compare shells 138
and 139 together, between 0.0288752 and 0.0373883 pc, as well as
separately. Both clocks fall between original steps 42 and 43.

| Fine step | Inner T (K) | Outer T (K) | Fine mass-weighted T (K) | Coarse T (K) | Coarse T with halved targets (K) |
|---:|---:|---:|---:|---:|---:|
| 83 | 51.610 | 176.579 | 128.468 | 154.99059 | 154.99043 |
| 98 | 3.665 | 231.067 | 143.377 | 154.98079 | 154.98062 |

A comparison of mean temperatures alone would suggest *improving*
agreement. The temperature separation of the children grew from 125
to 227 K. The shared outer face at 98 moves at −0.26182 km/s on
the fine grid and +0.00477 km/s on the coarse grid, positive outward.
The mass enclosed there differs by 0.58% relative to the coarse
solution. The [comparison across all 100 parents](paired.csv) also
shows adjacent pairs with large deviations. At 98, parents 68 and
69 have fine means of 98.57 and 177.83 K and coarse values near 155 K.
These are mass-weighted temperatures using ρ times shell volume.
They are not temperatures recovered by inverting a combined EOS.

## Clocks and controls

Start from the original Run 63 checkpoint at 41 each time. The
[control](control.csv) reproduces 42 and 43. The other two trials
reproduce 42 and then advance independently to both Run 65 times,
without loading any Run 65 fields into the solver. The two-part
differences cannot each be represented as a single Float64
duration. The [first replay](matched.csv) subdivides to hit the
specified clocks exactly. The [second](halves.csv) additionally
targets the midpoint of every accepted interval after 42. Its
controller sometimes takes more than one step to reach a target.

Excluding warmup, the trials take 14 and 31 accepted steps,
132 and 277 GMRES iterations, and 42 and 93 H₂ transfers respectively.
Neither has a rejection. The temperature of parent 70 changes by
less than 0.00017 K under that local time refinement. This only
tests the final coarse interval. The two trajectories already
differ at the start of that interval. The results establish a
spatial resolution problem for this experiment and do not identify
a converged physical solution on either grid.

## Reproduction

Use the [fine decline](../README.md) and the [coarse history](../../../../nuclear/README.md)
with single-threaded BLAS and Julia, OUT containing fine98 and through583,
and an unused comparison directory. Both simulations use solver S at
`7dafa1ed`. The Julia controls verify exact states before comparison.
The Python check requires matching HDF5 files, step counters, clocks,
initial exterior and halo, along with the same radial mesh at every
replay step.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/199/cold/decline/shared
d="$OUT/fine98"
b="$OUT/through583"
u="$OUT/pair98"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" -e '
include("scripts/refine_cloud_step.jl")
include("scripts/verified_cloud.jl")
include("scripts/cloud_window_steps.jl")
using LinearAlgebra
@assert Threads.nthreads()==BLAS.get_num_threads()==1
lit,root,pin,fine,other,out=ARGS
verify_cloud_inputs(root,pin,41,43)
verify_cloud_inputs(fine,other,[83,98])
_,cfg,bc=Experiment.restore(root;exact_runtime=true)
@assert read(joinpath(root,"boundary.toml")) == read(joinpath(fine,"boundary.toml"))
clocks=[_clock(archived_cloud_state(root,cfg,k)) for k in (42,43)]
targets=[_clock(archived_cloud_state(fine,cfg,k)) for k in (83,98)]
@assert clocks[1]<targets[1]<targets[2]<clocks[2]
mkdir(out)
for name in ("control","matched","halves")
    s=archived_cloud_state(root,cfg,41)
    path=mkdir(joinpath(out,name))
    goals = name=="control" ? clocks : [clocks[1];targets]
    if name=="halves"
        sequence=joinpath(out,"matched","sequence.csv")
        goals=accepted_clocks(sequence,s,goals,3;subdivide=2)
    end
    advance_window(lit,root,path,s,cfg,bc,goals,i -> i==1 || name=="control")
end
verify_cloud_inputs(root,pin,41,43)
verify_cloud_inputs(fine,other,[83,98])
' "$TABLES" "$Y" "$b/prefix.sha256" "$FINE" "$d/prefix.sha256" "$u"
python3 -B test/check_cold_window.py "$Y" "$b/prefix.sha256" "$FINE" "$d/prefix.sha256" "$u" "$u/paired.csv" 41 83 98
cmp "$u/paired.csv" "$p/paired.csv"
for name in control matched halves
do
  cmp "$u/$name/sequence.csv" "$p/$name.csv"
done
```
