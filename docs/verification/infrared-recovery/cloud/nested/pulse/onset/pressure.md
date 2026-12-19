# Pressure offset and the sign of the drive at face 136

[Measurements](pressure.csv) · [Cooling history](README.md) · [Independent thermodynamic limits](../../../../../z19-density/branch-response/stress/README.md)

The archived 202-shell calculation with solver d8a19c71 develops a
cold shell. Does its buoyancy indicator remain positive because of
the adiabatic index, or because the ambient pressure includes a large
radiation background? This offline calculation varies those two inputs
independently. The sign at step 94 follows the pressure offset at
**both** tested indices.

## What is measured

For the outward log density jump h, Titan uses the numerator
N = h − Δln P / Γ₁. Positive N drives buoyancy before eddy losses.
With centre separation d, mixing length ℓ and speed w the exported
drive is ℓN/(2d) and the renewal rate is 2w/ℓ. Thus the product
of drive, d and renewal rate divided by w recovers N. We use the
checkpoint speed, arithmetic shell centres and Float32 frame rates.
Zero speed leaves this reconstruction blank. The numerator differs
from the density deficit after radiative losses and does not determine
the speed or flux by itself.

For the controls, take the [neutral H and He approximation](../README.md)
in each shell with pressure p = ρRT. Evaluate Δln(p+B) with either
zero offset or a uniform B = a(54.5 K)⁴/3. Use either the arithmetic
mean of the two exported Γ₁ values or 5/3. The actual solver uses
the evolved radiation stress and gas EOS. The neutral control with B
and the exported index agrees with the recovered N to within
5.45 × 10⁻⁷ absolute over 21 moving samples through step 108.

| Step | Recovered N | Exported Γ₁, B | Exported Γ₁, zero | 5/3, B | 5/3, zero |
|---:|---:|---:|---:|---:|---:|
| 55 | +0.000497 | +0.000497 | −0.000093 | +0.000497 | +0.000025 |
| 60 | −0.000099 | −0.000099 | +0.001605 | −0.000100 | +0.001265 |
| 70 | +0.002384 | +0.002384 | +0.05074 | +0.002371 | +0.04108 |
| 83 | +0.08194 | +0.08194 | +0.00533 | +0.08195 | +0.02066 |
| 85 | +0.08805 | +0.08805 | −0.06778 | +0.08808 | −0.03660 |
| 94 | +0.08917 | +0.08917 | −0.43774 | +0.08929 | −0.33228 |
| 105 | +0.07572 | +0.07571 | −0.93010 | +0.07592 | −0.72887 |

At step 94, B is 1,291 times the inner neutral gas pressure. The
uniform offset contributes no pressure difference, but reduces the
logarithmic jump enough that N nearly equals h. At fixed Γ₁, solving
N = 0 gives B* = (p_outer − p_inner)/expm1(Γ₁h) − p_inner. The table
file reports B*/B for Γ₁ = 5/3 when a unique nonnegative solution
exists. At 94 this is **0.00412**. This sensitivity is a property of
the formula. It gives no physical prescription for removing a fraction
of the CMB from the radiation groups.

## Does the sign discrepancy start before the runaway?

The monitor also evaluates (2h − 3Δln T)/5, the same gas limit with
constant composition, at every saved frame. The rounding column
propagates half a Float32 spacing for each stored log density and
temperature through that linear combination. This covers profile
storage only. The composition approximation and discretization errors
are separate.

At step 53 the exported drive first becomes positive at 136 while
this control is −1.292 × 10⁻⁴ with rounding uncertainty 2.09 × 10⁻⁶.
The control turns positive at 55. It remains positive at step 70 when
the exported drive becomes positive again. At 83 and 84 the control
goes from +0.02066 to −0.00704 while the exported drive remains
positive. Thus the offset can explain a persistent sign difference
during the later cooling. The earlier agreement at step 70 cautions
against attributing the entire event to that offset. These tests do
not determine the response at intermediate optical depths or change
the radiation boundary, convection equations or initial conditions.

## Reproduction

Use the verified archives from the [pulse report](../README.md).
Set g to this directory and w to the scratch directory containing
review. Pressures are in dyn cm⁻² and times in seconds.

```bash
export PYTHONPATH=test:scripts
python3 -B -m unittest test_nested_pulse
python3 -B test/check_pulse_drive.py "$w/review/matched202" "$w/pressure.csv" 136 \
  0 45 50 55 60 65 70 75 80 82 83 85 87 89 90 93 94 97 100 104 105 106 107 108
cmp "$w/pressure.csv" "$g/pressure.csv"
```

To inspect all frames, include `fixed_gas` and `fixed_gas_rounding`
in the [history example](README.md) and select the desired steps.

## Independent start with revised material fluxes

The new 202-shell calculation at 471c4992 also first shows positive
drive at face 136 on step 53. Its clock is 7.718284 × 10¹² s. The
older cloud reached step 53 at 7.720383 × 10¹² s. Both place the
strongest convective cooling inside the fitted region in shell 143.
Both show rising density across faces 118–147 around the probe.
These are independent trajectories with different adaptive time grids.

At this step in the [new history](profile53.csv.xz), the two shells
at the probe have temperatures 155.4234 and 155.4808 K. The
[pressure test](first53.csv) gives a reconstructed N of +0.00022731
and a neutral reference at the exported index of +0.00022731 with
the uniform offset, −0.00021965 without it. This sign disagreement
already exists at onset. The peak convective loss in shell 143 is
3.31 × 10⁻⁵ erg g⁻¹ s⁻¹ against 4.65 × 10⁻⁵ from H₂. The first sign
change alone does not demonstrate that the subsequent runaway recurs.

Repeat the [fine run](README.md) through at least 53. The
[prefix hashes](prefix53.sha256) identify the locally verified
checkpoints and ledgers. Provenance paths and performance measurements
depend on the machine. Rebuild and compare the numerical tables with

```bash
python3 -B scripts/cloud_slice.py "$w/mesh202" 0 53 "$w/pin53"
python3 -B test/check_nested_pulse.py "$w/mesh202" "$w/profile53.csv" --monitor 136 53
xz -dc "$g/profile53.csv.xz" |cmp - "$w/profile53.csv"
python3 -B test/check_pulse_drive.py "$w/pin53" "$w/first53.csv" 136 52 53
cmp "$g/first53.csv" "$w/first53.csv"
```

## Explorer check

Open Convection and select **Buoyancy criterion at the outer face**.
The curves show the reconstructed numerator and the constant-composition
ideal gas estimate. Select a zone to probe its outer face. The latter
curve has a gap where rounding alone could reverse its sign. The
former needs nonzero turbulent speed and resolved shell widths.
Both are derived from the existing frames without extra simulation output.

With the two scratch directories above, set old to the extracted
review/matched202 directory. Using Node with Playwright and Chrome,
check the mobile readout and profiles against the sample tables.
These tests route requests to local files.

```bash
PYTHONPATH=test:scripts python3 -B - "$old" "$w/history.csv" <<'PY'
import sys
from pathlib import Path
from check_nested_pulse import history,save
save(Path(sys.argv[2]),history(Path(sys.argv[1]),133,136,core=168))
PY
node test/explorer_buoyancy.cjs "$old" "$g/pressure.csv" "$w/history.csv" 94
node test/explorer_buoyancy.cjs "$w/pin53" "$g/first53.csv" "$w/profile53.csv" 53
```
