# H₂ turnover during the interval ending at step 206

All three replays start from the same [step 205](../checkpoint-205/sha256).
The duration is 64,946,724.449819416 s. All reach the same two-part
clock without retries. These use the partitioned experiment from the
[previous refinement study](../../through200/refinement/README.md).
The single replay differs from the [reference](coincidences.csv)
by at most 3.73 × 10⁻⁸ K and 1.34 × 10⁻¹² in H₂ fraction.

## What changed at the centre?

The fraction of H nuclei in H₂ starts at 0.9908173511. At quarter
resolution the [chemical source](turnover.csv) is positive after
0.515 years (+5.21 × 10⁻¹² s⁻¹) and negative after 1.029 years
(−3.04 × 10⁻¹³ s⁻¹). These samples bracket a sign change in this
discretization. They do not locate the exact physical reversal.
By the final clock 40 of 99 interior shells have a negative H₂
source at each resolution. The outer boundary is excluded from
this transport audit.

| Substeps | Final central fraction | Change | Chemistry | Advection | Central binding (erg g⁻¹ s⁻¹) |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.9907642590 | −5.30921 × 10⁻⁵ | −5.30920 × 10⁻⁵ | −7.06 × 10⁻¹⁴ | −20.99 |
| 2 | 0.9907793026 | −3.80485 × 10⁻⁵ | −3.80485 × 10⁻⁵ | −8.99 × 10⁻¹⁴ | −20.20 |
| 4 | 0.9907822282 | −3.51229 × 10⁻⁵ | −3.51229 × 10⁻⁵ | −9.54 × 10⁻¹⁴ | −19.94 |

The full-step decline is 51% larger than the quarter-step result.
The small error relative to the total abundance conceals a much
larger error relative to the change. Successive [profile differences](profiles.csv)
decrease from 1.50 × 10⁻⁵ to 2.93 × 10⁻⁶ for H₂ and from 0.377 K to
0.104 K for temperature. The direction of the change is robust, but
its magnitude is still sensitive to resolution. This local trial
does not estimate accumulated trajectory error.

[Central line loss](power.csv) changes from 156.10 to 155.49 erg g⁻¹ s⁻¹.
Central neutral dissociation absorbs energy while the integrated
neutral source still releases energy. The absolute adjusted energy
defects divided by [integrated line escape](audit/checked.csv) are
4.02 × 10⁻⁸, 5.35 × 10⁻⁸ and 1.72 × 10⁻⁸, respectively.

## Shell accounting

The observer checks the actual [two stage residuals](h2-stages.csv)
against the stored chemistry and fluxes in every interior shell.
Write m for shell gas mass, x for the H₂ fraction, I for net mass
inflow and A for the net advected flux of m x. Subtract the mass
equation at the abundance used by the transport reconstruction.
For the trapezoidal stage, A − (x₀ + xγ) I / 2 changes composition.
Divide its time integral by the mean shell mass. For BDF, use
A − x₁ I and divide by the extrapolated mass m* = mγ + B (mγ − m₀).
The first-stage increment carries weight (1+B) mγ / m* in the
final change, with B = (1−γ)² / [γ (2−γ)] and γ = 2−√2.

Subtracting x₀ I at both stages would assign some chemical change
to advection even in spatially uniform gas. The manufactured tests
cover uniform evolving composition and dilution by inflow. All
693 shell increments retain the nonlinear residual, mass imbalance
and arithmetic remainder separately. Mixing is zero at the centre.
The largest absolute remainder is 2.42 × 10⁻¹⁶. This is an identity
check on saved terms, independent of the time discretization error.

## Reproduction

Use the [parent setup](../README.md#reproduction), including the
original solver. Set `v="$r/through210"`. To regenerate the replays
in a fresh folder use the following command.

```bash
"${j[@]}" -L scripts/partition_turnover.jl scripts/cloud_lw_partition.jl \
    "${inputs[@]}" "$v" "$OUT/refine206" 206
```

To verify the saved data, run the following checks. The observer
digest refers to the measurement code and does not modify the
physical checkpoint contract.

```bash
export PYTHONPATH=test:scripts
d="$v/refinement"
python3 -B test/test_h2_turnover.py
for n in 1 2 4; do
    python3 -B test/check_lw_endpoint.py - "$d/split$n" "$OUT/check$n.csv"
    cmp "$d/check$n.csv" "$OUT/check$n.csv"
    python3 -B test/check_lw_exposure.py --held "$Y/config.toml" "$OUT/held$n.csv" "$d/split$n"
    cmp "$d/held$n.csv" "$OUT/held$n.csv"
done
"${j[@]}" test/check_lw_endpoint_series.jl --partition-refine "${inputs[@]}" \
    "$v" "$OUT/audit206" 206 "$d"/split{1,2,4}
diff -r "$d/audit" "$OUT/audit206"
python3 -B test/check_lw_convergence.py "$OUT/audit206" "$d"/split{1,2,4} \
    "$OUT/profiles.csv" "$v" "$OUT/coincidences.csv"
cmp "$d/profiles.csv" "$OUT/profiles.csv"
cmp "$d/coincidences.csv" "$OUT/coincidences.csv"
"${j[@]}" test/check_h2_refinement.jl "${inputs[@]}" "$v" "$d" "$OUT/power206" 206
cmp "$d/power.csv" "$OUT/power206/power.csv"
python3 -B test/check_h2_turnover.py "$v" "$d" 206 "$OUT/turnover.csv"
cmp "$d/turnover.csv" "$OUT/turnover.csv"
```
