# Native infrared power matching

See the [Run 84 analysis](density/README.md) for the later collapse,
LW heating sensitivity, thermal replays and the 101-shell comparison.

The solver is on `science-ir-power` at
`f3655f905a305c94740e5b13b1698f3f278908e5`. The verification
scripts run from this checkout with Julia's project set to that
solver. The numerical change is opt-in. It propagates the thick
fraction of a face power discrepancy into the outgoing rays and
accounts for this increment exactly once in the adjacent shell.
The optical depth weights, reaction network, other groups, line
coupling and Newton tolerances retain their original settings.

## Results

[Data archive](matched.tar.xz) · [Run 74 differences](diff74.csv)

The single-threaded replays used the archived controller proposals
and targeted the same final two-part clocks. Counts include retries.
The original column refers to the old solver. The integrated column
is the new solver with power matching enabled.

| Source and interval | Accepted steps, original → integrated | Rejections | GMRES iterations | H₂ transfers |
| --- | ---: | ---: | ---: | ---: |
| 74, after 164 to the clock of 200 | 36 → 9 | 14 → 0 | 3419 → 678 | 250 → 50 |
| 75, after 279 to the clock of 285 | 6 → 9 | 5 → 0 | 1252 → 757 | 58 → 46 |

Both integrated sequences match the solver decisions in the
[offline matching trials](../README.md). The 75 replay matched every
state including angular histories. For 74 the strict state comparison
failed at step 170. Density remained identical throughout. The maximum
absolute differences were 8.03 × 10⁻¹¹ K for temperature, 2.04 × 10⁻¹⁵
erg cm⁻³ for infrared energy and 4.67 × 10⁻¹⁵ for molecular fraction.
Relative flux errors in nearly empty bands need care. For example the
group 6 face flux can change sign, with a maximum absolute difference
of 1.25 × 10⁻⁵⁵ erg cm⁻² s⁻¹ across this interval.

The prototype formed the advected power as area × (speed × energy).
The energy equation uses (area × speed) × energy. An isolated
[roundoff control](../../../../../../../../../../../test/native_power_order.jl)
changing only that product in the native angular closure recovered
all nine prototype checkpoints exactly. Keep the energy equation's
order in the integrated solver.

Step timers including in-process compilation summed to 69.82 and
69.40 seconds for the two integrated trials. Julia attributed 4.75
and 4.74 seconds respectively to compilation in these calls.
Peak process RSS was 1.45 and 1.42 GiB, rounded, excluding the
separate one-time package build. Compilation on a fresh checkout was
expensive. The build worker alone exceeded 17 GiB RSS. Concurrent
load and cache state limit timing comparisons.

Runs 77–79 exactly reproduced all 65 accepted steps of Runs 71–73
over three million years. Full state datasets and controller records,
step decisions, frame bytes and ledgers agree. Step wall time summed
to about 185 seconds. This checks the transparent regime. The late
replays start from saved pre-failure states in the old calculation
and are separate experiments. None of these tests establishes a
resolved protostar or a continuous result through dissociation.

[Run 80](centre/README.md) continues this grid to a numerical failure
after step 190. The first sphere is then wider than the central Jeans
length. Its energy budget shows strong cooling from gravity work.
The [refined cloud](spatial/README.md) subdivides this first sphere
and tests the same three early target times.

## Archive verification

Use the parent extraction with `root` and `p` as in the parent guide.
The archive includes one copy of the managed solver source, the
three cloud segments, and three replay windows.

```sh
set -eo pipefail
export PYTHONPATH=scripts
here="$p/matched"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/matched.tar.xz" -C "$root"
python3 -B test/check_native_power_prefix.py "$root" "$root/matched"
python3 -B test/check_native_power.py "$root" "$root/matched/window75" 75
python3 -B test/check_native_power.py "$root" "$root/matched/order74" 74
python3 -B test/check_native_power.py "$root" "$root/matched/window74" 74 --report | cmp - "$here/diff74.csv"
```

## Comparisons with the archived experiments

Follow the [archive instructions](../README.md) through unpacking
both archives and supplying the runtime record in the temporary
repeat/control directory. Keep the `root` and `LIT` variables. Set
`M` to the solver checkout above, with its dependencies installed
using the archived manifest. These commands use Julia 1.12.6,
one Julia thread, single-threaded OpenBLAS and the original
optimization settings. Each Julia invocation is a new process.
The replay input is the exact checkpoint preceding a measured
infrared bound failure. The only configuration change enables
`radiation.matched_ir` for the replay. The window tests use the native
solver. Only the separate order control replaces a method in memory.
All three tests load the physical state without manual adjustments.

```sh
set -eo pipefail
export PYTHONPATH=scripts
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
trials=$(mktemp -d)
for i in 74 75; do
    julia --startup-file=no --project="$M" test/native_power_window.jl \
        "$LIT" "$root" "$trials/window$i" "$i"
done
python3 -B test/check_native_power.py "$root" "$trials/window75" 75
python3 -B test/check_native_power.py "$root" "$trials/window74" 74 --report | cmp - "$here/diff74.csv"
julia --startup-file=no --project="$M" --compiled-modules=existing \
    test/native_power_order.jl "$LIT" "$root" "$trials/order74" 74
python3 -B test/check_native_power.py "$root" "$trials/order74" 74
```

## Independent start

Run 77 uses the same 71 shells, fitted core, static halo, outer
inflow and 20,000 solar masses of gas as Run 71. It starts from
the z = 19 input. This mesh is a controlled numerical comparison.
The first radius of 53.8559 solar radii does not resolve the center
at the much later dissociation epoch.

```sh
"$M/bin/titan" run z19 --cloud-msun 20000 --nz 71 \
    --inner-rsun 53.855921754125774 --rtol 0.005 --compatible-gravity-work \
    --h2-tables "$LIT" --cia --matched-ir --support-msun 72.48364088190752 \
    --h2-iteration secant --every 1 --snap 1 --steps 256 --wall 5400 \
    --until 3.15576e12 --out "$trials/z71"
"$M/bin/titan" branch "$trials/z71" --out "$trials/z71-1M" --existing-cache \
    --h2-tables "$LIT" --every 1 --snap 1 --steps 512 --wall 5400 --until 3.15576e13
"$M/bin/titan" branch "$trials/z71-1M" --out "$trials/z71-3M" --existing-cache \
    --h2-tables "$LIT" --every 1 --snap 1 --steps 512 --wall 5400 --until 9.46728e13
python3 -B test/check_native_power_prefix.py "$root" "$trials"
# Run 80 reproduces a numerical failure after step 190.
"$M/bin/titan" branch "$trials/z71-3M" --out "$trials/z71-collapse" --existing-cache \
    --h2-tables "$LIT" --every 1 --snap 1 --steps 512 --wall 5400 --until 3.15576e14
```
