# Optical exchange and Balmer opacity at the accretion shock

The [single-shell transfer benchmark](shell/README.md) tests the effect
of resolving Hα and the other Balmer lines at these same populations.

Two different balances produce the [paired optical peaks](../README.md).
In the hotter gas, hydrogen lines transfer substantial energy to group 2
(0.7551–11.2 eV). At the later peak in the next, cooler shell, net
continuum emission accounts for almost the entire luminosity increase.
The local Hα opacity deserves a separate transfer test before interpreting
the light curve.

## What supplied the radiation?

At each sampled maximum of the luminosity at face 46, take the shell
with the largest outward increase ΔL inside that face. All powers below
are local to that shell, in L☉. Positive sources add to the radiation.
Hα is part of the Balmer sum, which is part of the atomic term.

| Step | Shell | T (K) | ΔL | Continuum | Atomic | Balmer | Hα | Inferred storage |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1914 | 28 | 2576 | 9.18 | 9.18 | 0.004 | 0.001 | 0.004 | 0.0005 |
| 1999 | 28 | 4607 | 4.18 | −38.22 | 42.43 | 37.88 | 15.99 | 0.0098 |
| 2023 | 29 | 2492 | 16.94 | 16.94 | 0.008 | 0.001 | 0.013 | 0.0010 |
| 2117 | 29 | 4540 | 12.73 | −25.21 | 37.98 | 33.76 | 14.25 | 0.0159 |
| 2155 | 30 | 2431 | 29.94 | 29.90 | 0.042 | 0.008 | 0.073 | 0.0011 |
| 2257 | 30 | 4513 | 37.32 | 3.69 | 33.69 | 29.86 | 12.97 | 0.0269 |

The [endpoint budget](exchange.csv) includes the other extrema and
shock crossings. Its identity is

    ΔL = continuum + line + work + motion − implied

Here work is minus the radiation force work on gas. Motion includes
advection, pressure work and the moving-background correction.
Reevaluating the same state on both sides of the time difference sets
storage to zero in the diagnostic residual. Its negative gives the
instantaneous storage rate required by the other terms. At 2257 the
measured backward and forward changes in stored optical energy divided
by elapsed time were 0.02518 and 0.02794 L☉. Both checks use the two
words of the checkpoint energy and clock. None of these endpoint
estimates reconstructs the time integral of the implicit stages.

The outer streaming weight was zero at all three hotter peaks.
The continuum term changes sign between 2117 and 2257. At 2257 its
gross emission was 262,248 L☉, so subtracting absorption from a
rounded explorer emissivity would lose considerable precision.
The calculation uses Titan's compensated exchange directly. H₂ line
transfer has its own gas term. The group 2 line term here contains
the H and He atomic transitions including two-photon processes.

## How opaque is Hα?

For each of the three H I 3→2 components, use the actual level
populations, Einstein coefficient and occupation weight from the
atomic calculation. All three share the same photon energy in this
model. With thermal Doppler speed b = √(2 k T / m_H), the static
line-centre optical depth across one homogeneous shell of width Δr is

    τ₀ = Σ Δr A_ul λ³ [(g_u/g_l) w_ul n_l − n_u] / (8 π^1.5 b)

This is the Gaussian line-centre cross section in AtomTables.jl
written using the Einstein relation, including stimulated emission.
For linear radial velocity across the shell, the optical depth at
the frequency of the midpoint velocity is τ₀ √π erf(s/2) / s, where
s = |u_out − u_in| / b. The zero-gradient limit is τ₀.

| Step | s | Static τ₀ | Midpoint τ | Group extinction depth |
|---:|---:|---:|---:|---:|
| 1999 | 1.048 | 848,676 | 776,947 | 620 |
| 2117 | 1.064 | 519,435 | 474,294 | 296 |
| 2257 | 1.074 | 353,549 | 322,297 | 152 |

These [depth estimates](gradient.csv) describe the line core at
fixed populations. They exclude damping wings, impact and turbulent
broadening, spatial variation of the populations, redistribution and
transport through other shells. The group depth describes a much
wider frequency interval. The ratio of the two depths cannot be
used as a correction to group opacity or line cooling.

In this solver revision, AtomSolve.jl applies column escape factors
to ground-state resonance lines. Excited lower levels use the group's
radiation field in the population and energy equations. The spatial
flux calculation uses group means without a resolved Hα profile.
The earlier archive/julia/MGOpac.jl treatment distributes a tabulated
line contribution over groups, with its temperature blend starting
at log₁₀ T = 3.8, above these peaks. It does not supply a resolved
Balmer transfer solution here. A useful next comparison is a separate
frequency-resolved transfer calculation with the same populations,
velocity field and continuum. In particular, the Hα powers in this
table cannot be interpreted as escaping Hα luminosities.

## Reproduction

The offline check covers 423 checkpoints, 3,807 shell balances and 17
selected events. All 5,372 direct atomic transition products round to
the same binary64 values as independent rational evaluations of their
recorded factors. This checks arithmetic at fixed populations. The
largest discrepancy between the solver's aggregate corrected line
power and direct two-word recomputation is below 3 × 10⁻¹⁴ L☉.
The generalized pressure-work diagnostic also reproduced all 1,460
previous [streaming samples](../../travel/README.md) byte for byte.

Run from the verification checkout with Python 3.12, h5dump and
Julia 1.12.6. D is the clean solver checkout, RUN104 the managed run
and LIT its original H₂ table directory. The scripts read only the
pinned prefix. Use one Julia thread and one BLAS thread.

```sh
set -eu
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/optical/phase/exchange
w=$(mktemp -d)
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
test "$(git -C "$D" rev-parse HEAD)" = fd831f992e68da368b9c986de41b22e928c1544f
test -z "$(git -C "$D" status --porcelain)"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3 -B -m unittest test_optical_exchange test_optical_transport test_optical_phase
python3 -B - "$RUN104" "$w/input" <<'PY'
from cloud_slice import _copy_interval
from pathlib import Path
import sys
_copy_interval(Path(sys.argv[1]),1862,2284,Path(sys.argv[2]),1862,None)
PY
cmp "$w/input/pin/prefix.sha256" "$d/inputs.sha256"
cmp "$w/input/Manifest.toml" "$D/Manifest.toml"
julia --project="$D" --compiled-modules=existing --startup-file=no -t1 -O2 \
  test/optical_donor.jl --budget "$LIT" "$w/input" "$w/medium" 1862 2284 25 34
julia --project="$D" --compiled-modules=existing --startup-file=no -t1 -O2 \
  test/optical_lines.jl "$LIT" "$w/input" "$d/../events.csv" "$w/lines"
(cd "$w" && shasum -a 256 -c "$OLDPWD/$d/products.sha256")
python3 -B test/check_optical_exchange.py "$w/input" "$w/medium" "$d/../events.csv" "$w/exchange.csv"
python3 -B test/check_optical_lines.py "$w/input" "$w/lines" "$w/exchange.csv" "$w/gradient.csv"
cmp "$w/exchange.csv" "$d/exchange.csv"
cmp "$w/gradient.csv" "$d/gradient.csv"
```

The local supplement `replay-2284.tar.xz` contains the two diagnostic
directories and their checksums in 861,892 bytes. Its SHA-256 is
`9220004be644b2c4cdf8160c2ea82ed6838bb43d8b965702c92fc9c226f74da9`.
