# Accretion during the first 2.97 days after the surface criterion

[Interval ledger](surface.csv) · [Fixed radii](profiles.csv) · [Selected inputs](cases.tar.xz) · [Explorer verification](remote96.json)

Run 96 first met the sampled protostar criterion at step 577. The
central temperature rose from 6,891 K then to 39,334 K at step 1000.
The selected surface moved from 1.87281 to 0.66627 solar radii in
four inward jumps. In all 423 intervals the net change inside a
radius held constant over that interval was positive. All four
downward jumps in selected mass occurred during net inflow.

| Measurement over 256,863.3272 s | Mass change (M☉) | Mean rate (M☉ yr⁻¹) |
|---|---:|---:|
| Follow the selected surface | 0.00147166 | 0.18080 |
| Sum inflow at each interval's common radius | 0.00319260 | 0.39223 |
| Effect of the four face changes | −0.00172094 | −0.21143 |
| Keep the initial radius for the entire interval | 0.00234700 | 0.28835 |
| Keep the final radius for the entire interval | 0.00218747 | 0.26875 |

The first row is the sum of the next two. The last two are independent
measurements with fixed boundaries. None of these measurements by
itself identifies the mass that joins a hydrostatic star. The source
is the [continuous z = 19 run](../README.md) using solver `6607545c`,
the original molecular spectrum and 101 zones. Nearby fixed radii differ
by about 29%. The surface location and time of first detection still
need spatial and temporal refinement. This run provides no stellar
endpoint.

## What the explorer measures

Choose **Separate inflow from surface motion** or add
`?run=run96&view=accretion` to the explorer address. The view opens on
the first change of face. It uses the unrounded scalar radii, masses
and two-part clocks. Let A and B be the selected radii at the start
and end of one accepted interval. Define C = max(A,B).

* Inflow is M(end,C) − M(start,C). The rate divides by the accepted
  duration and uses a Julian year. This is an interval average of net
  accumulation, inferred from enclosed gas masses.
* Face selection contributes M(end,B) − M(end,C) plus
  M(start,C) − M(start,A). It is negative for an inward move.
* The total change is M(end,B) − M(start,A). Sum the selection terms
  and subtract them from the total change to get cumulative inflow.
  The independent check adds the individual inflows as rational
  numbers and compares the results through the browser's CSV export.

For different radii the smaller surface's snapshot must measure its
candidate shock at exactly C. The formula handles either direction.
It needs neither a guessed shock speed nor interpolation. For example,
from 584 to 585 the old radius gained 0.00005087 M☉. Changing the
selected face removed 0.00037774 M☉ from the count, leaving an apparent
loss of 0.00032687 M☉. The separate `Mdot_surface` diagnostic estimates
instantaneous flow farther out using averaged adjacent densities.

Missing clocks, skipped steps, an absent surface or a missing shared
radius break the sum. Each segment begins at the earlier sample of its
first valid interval. The start step, radius used for each difference,
mean inward rate and cumulative terms are available in History CSV.

On confirmed fixed spherical meshes the fourth curve uses the initial
surface of each continuous segment. The stored index counts the origin,
so profile array element `j_surface − 2` holds that mass. Check the
stored log radius, then subtract the initial full precision mass from
10 raised to the current Float32 log mass x. With u = 2⁻²⁴, the log
rounding estimate is |x| u/(1 − u) + 2⁻¹⁵⁰. The second term includes
half a subnormal spacing. Transform the upper error into linear
mass with expm1. A change smaller than or equal to this uncertainty
leaves a gap. This measures export precision only. The table above
uses the original double precision HDF5 masses.

## Checks and reproduction

The public comparison matched 54,699,176 profile bytes across 1,018
frames. For each checkpoint from 576 through 1000 it checked the clock,
central scalars, temperatures, densities, radii, enclosed masses and six
primordial species at export precision. The browser test exercised the
live viewer on loopback at 375 and 1280 pixels and checked intervals,
export, gaps, outward motion, reversed flow and appended data. The
last browser check loaded 1,023 frames. The history verification ends
at step 1000. The interval data precede all validation pauses.

The archive contains original configuration and provenance, the
diagnostic, solver and conservation prefixes through 1000, the matching
scalar frame index and 11 HDF5 checkpoints. The index alone cannot
render radial profiles. The checkpoints bracket first detection, all
four face changes and the end of the comparison. At faces 14 through
19 the independently summed shell density times volume differed from
the enclosed mass by at most 1.91 × 10⁻¹⁶ relative.

Run from the verification checkout with Python 3.11+ and HDF5 tools.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous/accretion
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/cases.tar.xz" -C "$w"
python3 -B test/check_surface_history.py "$w" "$w/check"
for f in surface profiles; do cmp "$p/$f.csv" "$w/check/$f.csv"; done
python3 -B test/test_explorer_server.py
```

For the full live or replay comparison set URL to the viewer root and
RUN to the corresponding original output. Use Node with Playwright
and its Chromium browser. The viewer must list this calculation as run96.

```bash
python3 -B scripts/explorer/verify.py "$URL" run96 "$RUN" --checkpoints 576 1000
node test/explorer_accretion.cjs "$URL?run=run96" "$p/surface.csv"
```

To keep within the four-core allocation the test scheduler briefly
suspended and continued the three cloud workers. Exclude timings for
the steps immediately after 1013, 1017 and 1022 on Run 96, 520, 525
and 531 on Run 97, and 383, 384, 387 and 389 on Run 98 when comparing
throughput. No solver input or accepted state was changed.
