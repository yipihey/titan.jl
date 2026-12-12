# Direct attenuation of an incident background

The velocity experiment treats the incident dipole as unattenuated.
Check this assumption against the gas state at each exported time.
The test uses the **continuum extinction in the angular solver**.
The H₂ line spectrum has its own transfer solution. The calculation
below does not bound H₂ line optical depth or stellar self-absorption.

For an impact parameter p, a full chord crosses at most a length

    ℓ_max = 2 √[(r_outer − r_inner)(r_outer + r_inner)]

of any one shell. This maximum occurs at the shell's inner tangent.
For p below that tangent the chord through the shell increases with p.
For p above it the chord decreases to zero. Multiply ℓ_max by the
shell extinction per unit length and sum over shells to obtain
an upper bound U_g for every straight ray in group g. Different
shells reach their maxima at different p, so this may overestimate
the actual maximum. The full diameter gives a lower bound on the
maximum. A hollow shell exercises the distinction.

Direct beam attenuation in group g cannot exceed 1 − exp(−U_g).
Weight these fractions with the [Planck temperature derivative](../README.md)
to bound the attenuation of the prescribed dipole. This checks the
loss of the direct term under the code's piecewise constant group
opacity. It cannot establish the error in the full moving radiation
field including re-emission, aberration and frequency redistribution.

The audit evaluates the coupled gas opacity at each checkpoint without
taking a timestep or recomputing the H₂ level populations. It integrates
radial depth inward and compares both log₁₀ mass extinction and log₁₀
cell-mean optical depth with each Float32 explorer sample. The check
requires a checkpoint at each exported step.

```sh
julia --project=. -t1 -O0 test/test_bath_depths.jl
julia --project=. -t1 -O0 scripts/bath_depths.jl "$D/depths" "$D/z19-bath-initial" "$D/z19-bands-100" "$D/z19-totalflux"
```

Across the [three trials](depths.csv), all 97,200 profile values
matched the recorded Float32 samples in 81 frames. The largest
bound was 2.050e−6 at step zero. The [group contributions](groups.csv)
show why the incident spectrum matters. The 54.5 K blackbody has a
second-group derivative weight of 3.93e−63 and still smaller weights
at higher energies. The fifth and sixth groups are already optically
thick along the diameter. A hot source could weight them strongly.
The bound applies only to the external bath in this early interval.
