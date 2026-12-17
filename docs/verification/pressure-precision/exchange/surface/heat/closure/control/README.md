# Run 92 at the wall limit

[Accepted steps](history.csv) · [LW sensitivity](response.csv) · [Cloud slice](control-end.tar.xz) · [Endpoint probes](probe/end-probe.tar.xz)

The unmodified control on `3895325d735670db142475bf27c3ce3c587420d8`
stopped at its wall budget at step 395. It retains the [step 330
handoff](../later/README.md) byte for byte. No states from the
correction trials enter this sequence. The final central density is
0.01482 g cm⁻³, temperature 26,214 K and xH₂ 0.04873. Fifteen shells
are outside the documented shielding range at every endpoint here.
They contain 6.54e-6 of the cloud H₂ at the last sample.

## What the LW field affects

The [opacity decomposition and v1 slab test](absorption/README.md)
separate sustained heating errors from a freely relaxing perturbation
and examine the molecular photon budget.

Repeat the [frozen gas experiment](../../../../lw/README.md) at
all 65 endpoints. Scale the group energy and flux together. Evaluate
the change in local heating over one step in units of cₛ² and the
change in interior face acceleration over that step in units of the
smaller adjacent cₛ. These are source sensitivities with gas and
composition held fixed. They are neither predicted changes after an
implicit solve nor estimates of the actual radiation solution error.

| Maximum over the interval | Value |
| --- | ---: |
| Unshielded forward dissociation rate × Δt | 5.05e8 |
| Forward rate × Δt with the implemented shielding | 2.41e-8 |
| Same quantity in shells within the temperature range | 8.37e-13 |
| Heating response to a one ppm LW change | 3.50 |
| Momentum response to a one ppm LW change | 1.51e-16 |

The largest heating change always occurs in shell 1. The largest
forward exposure occurs in shell 11. Both are hotter than 10,000 K,
so the numbers diagnose the implemented extrapolation only. The
cold-shell column is integrated from the outside in. The implicit
abundance sensitivity in the CSV isolates two pairs of reactions
and freezes other coefficients. It cannot establish the accuracy of
the coupled network.

In particular, a small shielded forward rate alone cannot justify
loosening the group tolerance. Recovery of the existing heating,
opacity and shielding treatment at high temperature needs separate
physics verification.

## Solver work

Over 11,193.55 physical seconds the control used 1,818.79 solver
seconds, 65 accepted steps, 19 Newton retries, zero time accuracy
rejections, 5,380 GMRES iterations and 333 H₂ transfers. Of these
iterations 2,023 were outside retained stages. At least 382 of 661
retained gas solves did not request another H₂ transfer. At the
shell with the largest local radiation energy residual ratio, group 4
contributes the largest absolute integrated residual on 50 steps and
group 2 on 15. This does not identify the cause of each rejection.
The sum of absolute global imbalances is 1.78e36 erg. Integrated
escaping H₂ energy is 2.12e40 erg.

## Reproduction

Use the [preceding archive and environment](../later/README.md).
The default LW checker rejects out-of-range temperatures. Explicit
extrapolation reporting adds the shell count and the temperatures
at both maxima. It does not change the solver.

```bash
t=docs/verification/pressure-precision/exchange/surface/heat/closure/control
(cd "$t" && shasum -a 256 -c archive.sha256)
(cd "$t/probe" && shasum -a 256 -c archive.sha256)
tar -xf "$t/control-end.tar.xz" -C "$work"
tar -xf "$t/probe/end-probe.tar.xz" -C "$work"
r="$work/control-end"
cmp "$work/ionizing/ck/ck_000000330.h5" "$r/ck/ck_000000330.h5"
python3 -B scripts/cloud_hot_core.py "$r" --work | cmp - "$t/history.csv"
python3 -B test/check_native_lw_competition.py --report-extrapolation "$r" "$work/end-probe" | cmp - "$t/response.csv"
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" -O1 \
    test/native_lw_competition.jl "$LIT" "$r" "$r/pin/prefix.sha256" "$work/new-probe" 331 395
diff -qr "$work/end-probe" "$work/new-probe"
```

Regenerate the slice with `python3 -B scripts/cloud_slice.py "$R92" 330 395 "$work/new-end" --parent "$P92"`.
