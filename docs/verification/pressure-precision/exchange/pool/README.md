# How much H₂ cycles through HD?

[Run 92 steps 137–151](run92.tar.xz) · [Molecular history](molecular.csv) · [Central rates](center.csv) · [Neutral balance](levels.csv) · [Exchange](exchange.csv) · [Coefficients](pool.csv) · [Stationary solutions](sensitivity.csv)

At step 151, central gas at 1915.48 K has 93.987% of its hydrogen
nuclei in H₂. Exchange with D and D⁺ consumes 22,773 of the net
92,687 molecules cm⁻³ s⁻¹ lost at the centre. The net LW rate is
−3.04e-16 in the same units. Neutral colliders account for a net loss
of 70,278 after cancellation of rates near 7.95e8 each. The local
neutral relaxation time is 7,153 s, compared with a step of 1.391e7 s.
The integrated cloud is still producing H₂ at this endpoint.

## Controlled calculation

Freeze temperature and the H, H⁺, H₂ and collider reservoirs at each
central sample. Normalize the three species D, D⁺ and HD by total D.
The rate pairs in s⁻¹ are a,b for D ⇄ D⁺, c,d for D⁺ ⇄ HD, e,f for
neutral exchange D ⇄ HD and u,v for neutral association and dissociation
D ⇄ HD. Each letter includes its fixed reactant factors. Julia checks
that the native molecular availability limits are inactive and solves
by cofactors. Python eliminates D⁺ using D⁺ = (a D + d HD)/(b + c)
and solves with the exact rational values of the recorded binary inputs.
Both calculations verify the native stationary solution. At stationarity
the exchange loss of H₂ per unit volume equals v n(HD) − u n(D).

The native stationary HD fraction of 0.968430700451 agrees with the
saved HD fraction to 5e-14 at step 151. Neutral exchange consumes
33,579 H₂ while ion exchange returns 10,804 per cm³ per second. The
three implied equilibrium values of Q = n(HD)n(H) / [n(D)n(H₂)]
differ, with 1.2424 for association, 3.9233 for neutral exchange and
1.9611 for the ion path.

For sensitivity, impose a common Q only on the rates. Keep the saved
hydrogen composition, a, b, u and the H₂ dissociation constant K₂.
Set the HD dissociation constant to K₂/Q. Reconstruct the reverse
exchange rates while holding both forward rates, then repeat holding
both reverse rates. Each choice gives the same figures shown here.
The [thermodynamic comparison](../../../z19-wide/three-body/hd-cycle/coupled/README.md)
explains the three choices of Q and spin conventions.

| Step 151 rates | Q | Fraction of D in HD | Stationary H₂ loss (cm⁻³ s⁻¹) |
| --- | ---: | ---: | ---: |
| Native | varies | 0.968431 | 22,774.76 |
| Matched to association | 1.24238 | 0.906666 | 2.758 |
| Matched to Titan Helmholtz energy | 0.80726 | 0.863239 | 4.041 |
| Matched to equilibrium partition tables | 2.18815 | 0.944779 | 1.632 |

The mismatch can sustain almost all of this stationary current. The
remaining current is possible because the saved hydrogen is slightly
out of equilibrium. This reduced system omits transport, other reaction
paths, radiation and thermal feedback. In particular, the instantaneous
24.57% exchange share cannot be interpreted as an abundance error.
No kinetic or thermodynamic coefficient in Run 92 was changed.

## Reproduce

Use the [parent environment](../README.md) including C, LIT, levels
and a fresh work directory. Set `archive` to `jp1c06468_si_002.zip`
from the [published supplement](https://doi.org/10.1021/acs.jpca.1c06468.s002).
The reader verifies its SHA-256 digest before interpolation.

```bash
pool=docs/verification/pressure-precision/exchange/pool
(cd "$pool" && shasum -a 256 -c archive.sha256)
tar -xf "$pool/run92.tar.xz" -C "$work"
r="$work/run92"
(cd "$r" && shasum -a 256 -c pin/prefix.sha256)
python3 -B scripts/cloud_molecular_history.py "$r" "$r/pin" | cmp - "$pool/molecular.csv"
python3 -B scripts/cloud_chemistry.py "$r" 138 151 | cmp - "$pool/center.csv"
python3 -B scripts/cloud_dissociation.py "$LIT" "$levels" "$pool/center.csv" \
    --solver "$r/pin/solver.csv" --level-response | cmp - "$pool/levels.csv"
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" -O1 \
    test/check_cloud_exchange.jl "$r" "$pool/center.csv" "$work/exchange.csv" "$work/pool.csv"
for f in exchange pool; do cmp "$work/$f.csv" "$pool/$f.csv"; done
python3 -B scripts/hd_pool.py "$pool/pool.csv" "$archive" | cmp - "$pool/sensitivity.csv"
python3 -B -m unittest test_hd_pool test_hd_partition
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" -O1 test/check_hd_exchange.jl
```

For a fresh slice use `python3 -B scripts/cloud_slice.py "$R92" 137 151 "$work/repeat" --parent "$P92"`.
The handoff checkpoint and next four checkpoints matched the parent
archive byte for byte. Work and energy integrals start at step 137.
