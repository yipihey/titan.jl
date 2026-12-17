# Can the central pressure force be represented?

The [molecular core study](molecular/README.md) continues Run 92 to
the first saved central H₂ fraction above one half.
The [timestep study](growth/README.md) identifies the equations
responsible for retries and compares two controllers at the same clock.
The [exchange study](exchange/README.md) follows the first maximum
in molecular fraction, tests the reverse rates and checks HD exchange.
The [candidate surface study](exchange/surface/README.md) follows
the same calculation through step 193, separating mass flux from
surface motion and checking pressure support and LW heating.

[Force measurements](moments.csv) · [Checkpoints and profiles](pressure.tar.xz) · [Mobile checks](mobile.jsonl)

The innermost force in the 101-shell z = 19 trials can fluctuate even
when successive temperature and density profiles agree. The central
radius is zero and the first outer face is at 1.6118792e9 cm. A small
pressure difference must balance the weight of extremely dilute gas.
The two pressures are stored as separate Float64 numbers.

For face j let M be half the sum of the adjacent shell masses, A the
face area and P the larger of the adjacent gas plus turbulent pressures.
The acceleration from a pressure change δP is A δP / M. Compare its
magnitude with the saved gravity including the halo.

* The column `ulp_over_g` takes δP to be the spacing above P in Float64.
* The explorer and `precision_over_g` use δP = 2⁻⁵² P. This continuous
  scale lies between one and two spacings for normal Float64 pressures.
  It avoids a factor of two jump when reconstructing a pressure near
  a power of two from rounded profile data.
* Neither quantity measures the total numerical error. The diagnostic
  concerns the resolution of the operands before subtraction. Saving
  more digits of the resulting acceleration cannot restore lost digits.

## Same clock at three million years

All three paths start independently at z = 19. At the step 65 join
each path reaches exactly 9.46728e13 s. The denominator of each
ratio is the magnitude of the corresponding gravity term.

| Path | First pressure acceleration | Pressure moment through face 16 | Pressure moment through face 31 |
| --- | ---: | ---: | ---: |
| Original, Run 88 | 29.124 | 0.955512 | 0.993095 |
| Gas energy check | 58.249 | 1.006558 | 0.993103 |
| Gas check and LW angular response, Run 92 | −58.249 | 0.997625 | 0.993112 |

Each force moment sums the acceleration times face radius times M
over the indicated interior faces, including both half-shell masses
at the last face. These are instantaneous diagnostic sums. Momentum
transport, radiation, viscosity and the time derivative also enter the
dynamics. The net moment includes the first three using the saved total
force before component rounding. The closure column checks rounding of
the saved decomposition. The innermost swings have little weight here.
The agreement in larger volumes does not validate the first-face force.

In Run 92 at the join, one pressure spacing gives 29.1 times gravity
at face 1, 0.0159 times gravity at face 16 and 6.84e-6 times gravity
at face 31. At step 77 these ratios have decreased to 0.291, 1.59e-4
and 6.84e-8. The denser gas needs a larger pressure contrast. At still
higher densities the opposite difficulty can arise when the central
Jeans length shrinks below the mesh spacing. See the
[gravity work audit](../lw-predictor/origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/work/README.md).

## Scope and independent checks

The archive holds three fixed prefixes starting at the step 65 handoff.
The original ends at 190, the gas check at 185 and the angular run at 87.
The last steps represent different times. Each archive directory includes
the original HDF5 files, input and checkpoint digests, committed ledger
rows under `pin`, the binary profile prefix and the corresponding entries
of the frame index. History CSV files also include the earlier segments.
These are analysis copies. No writer state or restart marker was created.

Rebuilding gas and turbulent pressure from the full checkpoints matched
all 8,370 pressure accelerations after the same Float32 export rounding.
The phone display uses the sound speed inferred from mean velocity
and Mach number, Pgas = 3ρcₛ²/5, turbulent pressure fraction and shell
volumes. This is restricted to the fixed spherical cloud model identified
from its checkpoint inputs. The largest relative difference against
the full calculation of the continuous scale across 447 samples in
Runs 88 and 92 was 1.60e-6 or less. Unavailable inputs leave gaps.

## Reproduce

In the verification checkout use Julia 1.12.6, the pinned Manifest,
and a clean solver checkout C at 3895325d735670db142475bf27c3ce3c587420d8.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
d=docs/verification/pressure-precision
(cd "$d" && shasum -a 256 -c archive.sha256)
work=$(mktemp -d)
tar -xf "$d/pressure.tar.xz" -C "$work"
p="$work/pressure"
for case in angular checked original; do
    (cd "$p/$case" && shasum -a 256 -c pin/prefix.sha256)
done
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" \
    test/cloud_pressure_spacing.jl "$work/repeat.csv" "$p" "$p"/{angular,checked,original}
cmp "$p/spacing.csv" "$work/repeat.csv"
python3 -B test/check_pressure_spacing.py "$p/spacing.csv" "$p"/{angular,checked,original} \
    | cmp - "$d/moments.csv"
```

For the public layout use the viewer root URL with trailing slash,
without a run query. The check requires Node and Playwright with Chromium.

```bash
node test/explorer_pressure_precision.cjs "$URL" "$d/moments.csv"
```
