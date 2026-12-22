# Graded z = 19 cloud startup

Runs 106 and 107 use the 20,000 solar mass z = 19 profile, inner
pressure fit through 72.48364088190752 solar masses, coupled H₂ transfer,
collision-induced absorption, matched IR and compatible gravity work.
The 101-shell calculation used 471c4992. The 137-shell calculation used
c345dfc6 and bisected the central sphere in radius and the next 35
logarithmic shells. Both have a stationary left face at zero. The
101-shell control on the second revision reproduced the original
startup checkpoints in the shared prefix.

## Common times

[Clocks](clocks.csv) agree through step 25. The first time difference
is −0.73154 seconds at step 26. Over the 25 shared steps, the maximum
difference in velocity change at corresponding faces was 1.423e-7 cm/s
at the outer face of shell 43, step 18. The last shared state, at
1.01000673176e11 seconds, shows a peak velocity change of about
−162 cm/s inside the fitted core. Inner refinement alone does not remove
that motion. See the [profiles of core statistics](shared.csv),
[regional contributions](regions.csv) and [integrated budgets](totals.csv).
At this time the two runs agree on 7.70346e32 erg/s of escaping H₂ line
power. This comparison does not test absolute transfer accuracy.

## Common densities

[First crossing brackets](crossings.csv) use log₁₀ of the primordial
hydrogen nuclei density in cm⁻³, calculated as 0.75ρ/m_H. Explorer
`logn_c` is log₁₀(ρ/m_H). The shift is −0.12494 dex. The script checks
both bracket endpoints against the full checkpoint densities and clocks.
Interpolate each field in log density using the recorded upper weight.
The central temperature and molecular fraction sample the first zone on
each mesh, whose volumes differ. Velocity is sampled on their shared
face at 1.6118792043e9 cm.

Across eight levels from 3.25 through 3.90, both runs cross each level in
the same step. Interpolated central temperatures differ by at most
1.12e-9 K, molecular fractions by at most 3.61e-15, and crossing times
by under 164 seconds. The interpolation uncertainty is not included.
These are differences between calculations at early times. They cannot
establish resolution of the later three-body molecular transition.

## Reproduce

Set F and J to the original run directories and CONTROL to the 101-shell
replay at c345dfc6. Use the startup tools in the verification checkout
at cefeefff and a new output directory. The bracket script is in the
audit checkout and needs h5dump. Both histories must include step 115.

```sh
PYTHONPATH="$VERIFY/test:$VERIFY/scripts" python3 "$VERIFY/test/check_inner_start.py" \
  "$OUT/base" "$OUT/fine" "$OUT/check" --graded --capture "$F" "$J" --control "$CONTROL"
python3 test/test_inner_crossing.py
python3 scripts/audit_inner_density.py "$F" "$J" "$OUT/crossings.csv" 115 \
  3.25 3.4 3.5 3.6 3.65 3.75 3.85 3.9
```
