# Runs 89–90 from the z = 19 cloud

[Costs and endpoint comparisons](costs.csv) · [Per-step audit](history.csv) · [Mobile test](live.jsonl) · [Run archive](managed.tar.xz)

The 101-shell cloud starts again from the z = 19 initial conditions,
with the same fixed halo, pressure fit, gas energy check, inflow, coupled
H₂ transfer, collision-induced absorption, convection and matched
time-dependent IR as the [control](../checked/README.md). The solver
checkout at 3895325d735670db142475bf27c3ce3c587420d8 adds
`--precond-lw`. Each initial HDF5 state and integrator dataset and
attribute matches the control under h5diff. The only input change
is the switch in the solver configuration. The manifest and boundary
files match byte for byte.

## First 100,000 Julian years

| Quantity | Gas check, 204d15a4 | Angular correction, 3895325d |
| --- | ---: | ---: |
| Accepted steps | 34 | 34 |
| Rejected attempts | 0 | 0 |
| Newton iterations | 267 | 267 |
| Linear iterations | 523 | 462 |
| H₂ transfers | 102 | 102 |
| Step 1 including compilation inside the step (s) | 314.53 | 344.88 |
| Steps 2–34 (s) | 158.34 | 197.44 |
| Process peak including compilation (GB) | 6.53 | 6.62 |
| Bytes allocated in step 34 (MB) | 154.47 | 176.95 |

The warm interval cost increased by 24.7% despite 11.7% fewer linear
iterations. Several early linear solves needed only one iteration.
Building the angular matrix carries a cost even in these cases.
These single measurements include other machine activity. The peak
resident memory includes Julia and compilation. Allocated bytes measure
cumulative requests during a step. Neither measures persistent array
storage in isolation. The archive omits the duplicate source tree,
which is recoverable from Git and identified by the run provenance.

At the matched final clock, the maximum temperature and H₂ fraction
differences are 3.52e-10 K and 1.34e-16 or less. The new central
temperature is 174.195 K and the central density is 3.517e-21 g cm⁻³.
Across the interval the largest temperature difference between the
first two shells is 1.61e-10 K or less. The mass ledger including
inflow closes to 1.19e-16 relative or better. Reconstructing gravity
from the shell densities gives no mismatches under the existing
diagnostic. All recorded line exchange tests pass and the two stage
powers reproduce the saved H₂ energies.

The peak unshielded LW forward rate sampled at each endpoint times its
step duration stays below 4.85e-7. The largest absolute LW contribution
as a fraction of the sum of absolute local rate contributions in the
chemistry diagnostic is 4.51e-6 or less. These numbers describe this
early segment. They do not establish spectral accuracy, as the
[cold step 77 study](../cold77/README.md) demonstrates.

## One million years

[Cumulative work table](costs-1M.csv) · [History through 1 Myr](history-1M.csv) · [Run 90 archive](managed-1M.tar.xz)

Run 90 continues Run 89 from step 34 and reaches exactly 3.15576e13 s
at step 52. The central gas is at 186.53 K and 6.3382e-21 g cm⁻³.
The maximum differences across all shells from the gas-checked
control are 4.63e-8 K in temperature and 6.54e-15 in H₂ fraction or
less. Over both segments each solver took 405 accepted Newton iterations,
164 H₂ transfers and two time error retries. Neither rejected a Newton
solve. The corrected solver reduced total GMRES work from 970 to 869
iterations. Step time excluding the first step of each process rose
from 254.57 to 314.07 s. The large savings at selected high-density
steps therefore cannot be applied to the whole cloud history.

## Restart test

[Work and energy at the restart](restart.csv)

Start a new process with the same Julia environment and the saved step
13 state. Reproduce step 14, observe the explorer frame, then advance
to step 15 with the same workspaces. Reload step 14 and repeat step 15
with fresh workspaces. Both routes agree exactly with the saved states,
including radiation and the two-part clock. The stage results agree.
The retained calculation reuses one H₂ transfer. The fresh calculation
evaluates it again. Both record 8 Newton and 12 linear iterations at
step 15 with identical held and escaped energies. The separate handoff
from Run 89 to Run 90 also passed the full step 34 checkpoint comparison.

## Live test

A 375 × 812 browser followed the published run at steps 4, 9 and 14.
The hash of each decoded profile buffer matched the saved binary prefix.
The displayed temperature and timestep matched the diagnostics CSV.
The two automatic updates reused 268,660 and 537,320 profile bytes
and transferred 57,471 and 59,406 compressed bytes respectively.
The test also compared the reconstructed performance history and
frame metadata to whole requests at the same version. The public
route was checked separately against the local files.

## Reproduce

Use the [control environment](../checked/README.md), Julia 1.12.6,
the matching Manifest.toml and verified tables at LIT. Set d to
the parent of this report and C to a clean solver checkout at
3895325d735670db142475bf27c3ce3c587420d8. Run these commands in
the verification checkout. Extract the control into root first.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
here="$d/managed"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/managed.tar.xz" -C "$root"
python3 -B test/check_thermal_mesh.py --precond-lw --segments 1 \
    "$root/checked" "$root/managed" | cmp - "$here/costs.csv"
python3 -B scripts/native_collapse.py --lw --central --mass-closure \
    "$root/managed/z101" | cmp - "$here/history.csv"
python3 -B test/check_cloud_restart.py "$root/managed/z101" "$here/restart.csv" 14
(cd "$here" && shasum -a 256 -c 1M.sha256)
tar -xf "$here/managed-1M.tar.xz" -C "$root"
python3 -B test/check_thermal_mesh.py --precond-lw --segments 2 \
    "$root/checked" "$root/managed" | cmp - "$here/costs-1M.csv"
python3 -B scripts/native_collapse.py --lw --central --mass-closure \
    "$root/managed"/{z101,z101-1M} | cmp - "$here/history-1M.csv"
```

To repeat the fresh workspace experiment, keep all numerical libraries
single-threaded and use a new output location.

```bash
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
work=$(mktemp -d)
run="$root/managed/z101"
python3 -B scripts/cloud_prefix.py "$run" 15 "$work/pin" --extend
julia --startup-file=no --compiled-modules=existing -t1 --project="$C" \
    scripts/check_cloud_restart.jl "$LIT" "$run" "$work/pin/prefix.sha256" 14 "$work/restart"
python3 -B test/check_cloud_restart.py "$work/pin" "$work/restart/restart.csv" 14
```

For a new experiment use a new output directory. The launcher requests
the control's comparison clocks of 0.1, 1, 3 and 10 Myr. These are
requested stops only. Each continuation uses the preceding saved
checkpoint, verifies its digest and checks the complete HDF5 join.
A numerical or resource stop is recorded separately from a target.

```bash
work=$(mktemp -d)
python3 -Bu test/run_lw_cloud.py "$C" "$LIT" "$work/trial"
```

For live verification run the following against the viewer while
the first segment has at least two refreshes left. Set URL to the
viewer URL including the run query parameter.

```bash
node test/explorer_cloud_live.cjs "$URL" "$work/trial/z101"
```
