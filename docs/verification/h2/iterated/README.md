# H₂ spin populations and line transfer on saved gas profiles

Revision `0bdf3c0` on the science-gravity branch produced three separate
100-shell diagnostics. None of these frames continues another. The
[fixture library](../../../../test/fixtures/abn02/library.toml) identifies
the exact cloud, dense and bounce checkpoints. The [source list](inputs.toml)
and [data digests](../tables.toml) identify the inputs used with Julia 1.12.6
on arm64 macOS.

## Reproduce

Use the [verification environment](../../abn02-manifest.toml) and a new
directory. The first test uses synthetic data. The second checks all 63
levels, 231 lines, collider grids and downward matrices against the archived
parser and rate routine at knots, geometric midpoints and exterior points.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
bin/titan test h2
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. test/test_h2_tables.jl ../popiii_lit
D=runs/h2-iterated
mkdir -p runs
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. scripts/h2_reference.jl ../popiii_lit "$D" cloud dense bounce --native
checks="$PWD/docs/verification/h2/iterated/SHA256SUMS"
(cd "$D" && shasum -a 256 -c "$checks")
bin/titan explore "$D/H2-cloud" "$D/H2-dense" "$D/H2-bounce"
```

Run the browser check in another terminal with the viewer address in URL.

```sh
NODE_PATH=$(npm root -g) node test/h2_explorer.cjs "$URL" runs/h2-iterated
```

The browser test reads all five H₂ fields and both new scalars. Each
profile value must equal its independently read CSV counterpart rounded
once to Float32. Touch probing, selection by URL and the range warning
are checked separately. Use the CSV files for Float64 energy accounting.
Hashes exclude timings and the argument list containing the output path.
Reproduction across architectures may require numerical comparisons.

The previous exporter at `912252b` computed the ortho fraction twice,
once by indexing the odd J levels and once by taking a view. The shared
calculation now uses the view in both places. This altered 158 of 300
ortho entries in the Float64 spin CSVs by at most 5.56e-16 absolute.
All frame files and the other 15 deterministic outputs were byte-identical.

## What changed

The [earlier transfer check](../conservative/README.md) held downward rates
fixed. Here v2 reads the files independently. It builds a single scratch
matrix per solve and reuses it across shells. Each population update splits
the H₂ density by the current odd and even J sums. The largest absolute
change in any population or ortho fraction must fall below 1e-12 in this
check. This tighter diagnostic setting tests consistency with the archived
local solution after the radiation sweep. It is not an evolution tolerance.
When both H and H⁺ are absent the two spin populations decouple. The
historical 3:1 convention is used for that underdetermined case.

The [population check](spin.csv) repeats the archived local solution with
the new final radiation coefficients. The largest shell sum of absolute
population differences is 6.28e-15. The [power budget](native.csv) agrees
with the frozen mixture to within 6e-14 relative in escaping power. Both
use the same CMB boundary and velocity convention. The line calculation
omits continuum extinction, stellar illumination and electron collisions.

| Profile | Escaping power (erg/s) | Iterations | Shells beyond a collider grid | Seconds |
|---|---:|---:|---:|---:|
| Cloud | 2.07492e33 | 3 | 0 | 2.72 |
| Dense | 7.71454e35 | 3 | 0 | 4.06 |
| Bounce | 7.71628e35 | 3 | 14 | 4.77 |

Downward coefficients interpolate in log rate versus log T. Each table
holds its endpoint outside its own grid, as in v1. Reverse rates use the
actual temperature. The H, H⁺ and both H₂ tables stop at 6,000 K. He
covers the full range here. The hottest bounce shell reaches 6,803 K.
Summing V times the absolute net line rate over the 14 hotter shells and
dividing by the same sum over all shells gives 2.947e-6. This fraction
does not bound the local error or the dynamical effect.

[Cost](cost.csv) measures the transfer call including matrix assembly.
It allocates 1.12–1.48 MB beyond the prepared workspace and inputs.
Process peak RSS reaches 2.64 GB including Julia compilation, the archived
checks and the full residual used by the explorer. A separate run before
adding the frame exporter reached 1.25 GB. Both figures exceed the
storage of the 1D state itself. The per-solve times preclude blindly
repeating the nonlocal calculation at each Newton residual evaluation.

The remaining coupling work includes testing the local material derivative,
the cadence and convergence of radiation updates, accounting for continuum
absorption once, and showing closure across a restarted dynamical interval.
The current hydrodynamic trajectories use analytic H₂ cooling.

## Verification record

Two fresh output directories from `0bdf3c0` matched all 27 hashes,
including the three Float64 spin profiles. The second run used 2.69,
3.84 and 4.23 seconds respectively and peaked at 2.69 GB. The table
test passed 271 checks and the synthetic H₂ test passed 155. The
first model-mismatch test had also changed the workspace dimensions
and tripped the dimension check first. The final test reverses the
line ordering with the same dimensions to isolate the model check.

Smoke, workflow, production and solver checks passed 111, 26, 184 and
12,309 assertions respectively with one Julia thread per suite and one
BLAS thread. The solver and production tests cover the existing coupled
equations. They cannot establish the accuracy of future H₂ coupling.

Chrome at 375 × 812 with touch emulation verified 1,500 H₂ field values
and six scalars via public Tailscale relay addresses. The served frames
from `912252b` matched the final files byte for byte. The viewer at
`1b818a7` compares table endpoints at the same precision as the stored
log temperatures. A shell at exactly 6,000 K rounds upward in Float32
log space and must stay inside the common table range. The full-precision
counts are in spin.csv. Run names are session-specific and the public
URL is intentionally absent from this report.
