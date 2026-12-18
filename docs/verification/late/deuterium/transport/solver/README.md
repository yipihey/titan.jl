# Testing the isotope option in the solver

The [active burning and temperature study](arithmetic/README.md)
tests the isotope and gas energy arithmetic on three time grids.

The [joint flux and projection trials](../README.md) can now be
reproduced without substituting functions in a running solver.
The fresh-run flag `--balanced-isotopes` selects bounded joint
reconstruction and limits the trace isotope projection to the
underflow guard. Both settings survive restart. Defaults, chemistry
and acceptance thresholds are unchanged.

**Keep this opt-in.** The signed deuterium balance error per unit
destroyed falls from +0.206 to −1.12e−7 on the 15-step grid. The same
interval takes 566 linear iterations instead of 431. Refining the
trial from 16 to 32 steps still moves the temperature of shell 2 by
89,295 K in the [original comparison](../profiles.csv).
The [historical fixture](../../README.md) has mixed provenance, a
negative inner face and no H₂ levels despite a legacy transfer flag.
These are numerical experiments. None is a physical continuation of
the low-density calculation.

## State and restart checks

Five independent sequences start at the same stored step 2637.
Each advances 63,737.661441429984 s. They comprise the native and
opt-in single-step checks, the two 15-step sequences and a 32-step
opt-in sequence. Compatible gravity work is used in all except native.
The 15-step sequences have eight scheduled targets. Each accepted
step is capped as in the archive. The replay passes the complete
midpoint and endpoint states through Julia's `isequal`, checks iteration
counts, actual durations and time error estimates, then writes and
reloads the endpoint with a new workspace. All 64 pairs matched the
archived experiments. The first two also matched with Julia optimization
disabled and the package compiled from source. The
[15-step comparison](isotopes.csv) allows only the two option differences.

The independent 12-zone Eulerian exercise compares [step 1](step1.csv)
and [step 2](step2.csv) at identical clocks and boundaries. The trial
resumed to step 3 at 9.5e6 s. The workflow tests also compare uninterrupted
and resumed checkpoints, diagnostic histories and Explorer output.
This short run checks configuration and restart behavior only.

## Allocation and elapsed time

[Measured solver work](cost.csv) · [Reconstruction allocations](storage.csv)

| Transport | Steps | GMRES | Prototype GiB | Integrated GiB | Prototype seconds | Integrated seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 15 | 431 | 1.781 | 1.805 | 46.70 | 46.77 |
| Joint with guard | 15 | 566 | 3.182 | 2.782 | 66.90 | 69.08 |
| Joint with guard | 32 | 1046 | 6.663 | 5.786 | 132.90 | 139.92 |

The 15 and 32 step trials allocate 12.6% and 13.2% fewer bytes than
the prototype. These are cumulative allocations inside the step calls.
They exclude HDF5 and workspace setup. The process high water mark was
2.86 GiB, including compilation in the opening native step. Building
the Julia package image separately took 894 s and exceeded 21 GB of
resident memory during compilation. This remains a substantial cost
on a fresh installation. Elapsed times include contention with other
single-threaded processes and show no speedup in these samples.

The [face test](../../../../../../test/check_isotope_storage.jl)
uses the accepted 13th step of the 15-step trial. The solver temporarily
stores face abundances in the still unused nuclear residual rows.
With 100 zones and 19 species the original method allocates 16,464
bytes per Float64 evaluation and 409,680 or 688,208 bytes for the two
derivative widths. The new method allocates 48 bytes in each case.
All 4,343 residual slots per type match the expected face values and
seeded derivatives or their original sentinel, including both boundaries.

The [test summaries](tests.log) record 2,009 direct isotope checks,
88 workflow, 12,899 smoke, 12,718 solver and 518 production checks,
plus 33 Python checks for comparisons and supervision. Counts are
per invocation and may cover some of the same behavior.
The additional unoptimized checks used the same commands with
`--compiled-modules=existing -O0` for the direct isotope tests,
face reconstruction, and only `native:1 guard:1` for the shorter
replay. Use fresh output locations for every invocation.

## Reproduction

Set T to the solver checkout at `d0c47ef65f60129d6f9c8893342c7efa6c802cb4`.
Start in the verification checkout containing the scripts from
`f8b0cebdea08d90ef0870bda2a4d06f819f9a6b1`. Measurements used an
Apple M5 Max, macOS 27.2.1, Julia 1.12.6, Python 3.12.7 and h5dump.
The [results archive](results.tar.xz) includes the solver Manifest.
Use a dedicated checkout for the matching environment.

```bash
set -eo pipefail
V=$PWD
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 PYTHONPATH=test:scripts
c=$(mktemp -d)
report="$V/docs/verification/late/deuterium/transport/solver"
(cd "$report" && shasum -a 256 -c inputs.sha256)
mkdir "$c/archive"
tar -xJf "$report/results.tar.xz" -C "$c/archive"
if [[ ! -f "$T/Manifest.toml" ]]; then
    cp "$c/archive/cloud/control/Manifest.toml" "$T/"
fi
cmp "$T/Manifest.toml" "$c/archive/cloud/control/Manifest.toml"
(
cd "$V"
d=docs/verification/late/deuterium
(cd "$d" && shasum -a 256 -c inputs.sha256)
(cd "$d/transport" && shasum -a 256 -c inputs.sha256)
mkdir "$c/inputs"
tar -xJf "$d/states.tar.xz" -C "$c/inputs"
tar -xJf "$d/transport/joint.tar.xz" -C "$c/inputs"
)
cd "$T"
julia --project=. --startup-file=no -t1 -e 'using Pkg; Pkg.instantiate(); using Titan'
julia --project="$T" --startup-file=no --compiled-modules=existing -t1 "$V/test/check_isotope_storage.jl" "$c/inputs/guard/8/end-13.h5" "$c/storage.csv"
julia --project="$T" --startup-file=no --compiled-modules=existing -t1 "$V/test/check_isotope_option.jl" "$c/inputs" "$c/main" native:1 guard:1 gravity:8 guard:8 guardfine:32
python3 -B "$V/test/check_isotope_cost.py" "$c/inputs" "$c/main/work.csv" >"$c/cost.csv"
python3 -B scripts/compare_cloud_states.py --balanced-isotopes "$c/main/gravity-8-15.h5" "$c/main/guard-8-15.h5" > "$c/isotopes.csv"
cmp "$report/isotopes.csv" "$c/isotopes.csv"
```

The [replay](../../../../../../test/check_isotope_option.jl) checks
the states directly. The [cost summary](../../../../../../test/check_isotope_cost.py)
additionally checks step order, work, error estimates and zero compilation
time within the measured grids. A new compiler or process may compile
different calls on demand. Inspect work.csv before comparing costs.

For the fresh cloud, restart and tests, continue in the same shell.

```bash
w="$c/cloud";mkdir "$w"
bin/titan list-problems >"$w/problems.txt"
bin/titan run eulerian --out "$w/control" --nz 12 --steps 2 --every 1 >"$w/control.log" 2>&1
bin/titan run eulerian --out "$w/trial" --nz 12 --steps 2 --every 1 --balanced-isotopes >"$w/trial.log" 2>&1
cmp "$w/control/boundary.toml" "$w/trial/boundary.toml"
for i in 1 2;do
python3 -B scripts/compare_cloud_states.py --balanced-isotopes "$w/control/ck/ck_00000000$i.h5" "$w/trial/ck/ck_00000000$i.h5" > "$w/step$i.csv"
done
bin/titan resume "$w/trial" --steps 1 >"$w/resume.log" 2>&1
bin/titan status "$w/trial"|sed -n '1,20p'
cmp "$report/step1.csv" "$w/step1.csv"
cmp "$report/step2.csv" "$w/step2.csv"
python3 -B -m unittest test_cloud_states test_supervisor
julia --project=. --startup-file=no -t1 test/test_isotope_flux.jl
for tier in smoke workflow solver production; do bin/titan test "$tier"; done
```
