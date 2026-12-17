# Lyman–Werner sensitivity at the Run 95 HD transition

[Step measurements](lw.csv) · [Input archive](steps.tar.xz) · [SHA-256](steps.sha256) · [HD retry study](../README.md)

Use the 30 consecutive 101-shell checkpoints from step 422 through
451. They span 48,549,329.42 s. The 29 accepted steps cost 7,301
linear iterations including retries. The archived solver revision
is `5cca66b4375fc5eb9ce5d0da346754240602c9fc`.

## How important is the field here?

At each pair of saved endpoints, evaluate the largest forward
H₂ photodissociation coefficient in any shell, times the accepted
step duration. Summing these maxima gives 3.1104 × 10⁻⁸ per molecule
without shielding and 5.8746 × 10⁻¹⁵ with Titan's inclusive outward
column. The sum of the largest absolute changes in shielded exposure
from holding the old field at the new gas state is 3.0665 × 10⁻²².
All gas temperatures lie in the shielding fit's 10–10,000 K interval.
These are frozen rate estimates. They bound interpolated rates with
no interior overshoot. Rapid unresolved changes, reverse reactions,
and the feedback of gas temperature and columns require the coupled
calculation.

## What is already relaxed?

The largest group 3 energy fraction at accepted endpoints is
2.958 × 10⁻¹⁴. NewtonScaling.jl gives maximum endpoint row weights
0.000296 in energy and 0.000290 in flux, including the flux scale
at both boundaries. Internal Newton iterates can have different
weights. The largest weighted row alone cannot diagnose a stalled solve.

ErrorControl.jl applies the same offset B = 0.05 max(ΣE₁, 10⁻³⁰)
to the radiation energy at all three stages in a shell. Here 1 denotes
the endpoint and the sum covers all groups. Set both optional
weights to their upper bound of one. Write L(E) = log(1 + E/B),
p = 1/γ, q = 1/(1−γ), A = (1−γ)/(3 rtol) with rtol = 0.0003125.
For a fixed pair of group energies the upper estimate is

    A |p L(E₀) + q L(E₁) − (p + q) L(Eγ)|.

At zero midpoint energy this is below unity in every shell. Solving
for the smallest positive midpoint giving unity requires at least
9.2859 × 10⁸ times the larger endpoint, taking the minimum over all
steps and shells with positive endpoint scale. This is an analytic
threshold for the stored endpoints. It gives no bound on a rejected
proposal or on the time spent in linear algebra.

## Recommendation

Keep the present tolerances. Test a cheaper approximation first as a
predictor or preconditioner, followed by the original residual checks.
If testing a relaxed field solve, compare predicted and corrected
fields at the same stage. In each shell, convert their difference to
an H₂ abundance change, heat increment and impulse using that stage's
duration and material response. Charge these against the remaining
local errors in abundance, gas energy and velocity. Reject the shortcut
if a bound is missing, a budget is exhausted, or positivity, transport,
photon exposure or energy closure fails. Verify cumulative escaping
flux and onset of irradiation under time and mesh refinement.
A fixed stellar age or a dissociation-only threshold misses
[strong continuum exchange](../../../../../lw-predictor/protostar/README.md).

For example, let δE and δF bound the unresolved field differences,
τ be the stage duration, C the unshielded forward coefficient per
unit LW energy density and x the current H₂ fraction. For fixed
material and forward loss alone, the exact difference in survival
is bounded by x τ C |δE| because the shielding factor is at most
one and exp(−z) has slope magnitude at most one for z ≥ 0. A
remaining absolute abundance allowance b therefore admits

    |δE| ≤ b / (x τ C)

for this channel when x τ C > 0. This automatically tightens the
permitted *relative* field error as the radiation grows. At x = 0
the test is vacuous and molecules forming during the stage must
still be considered. Apply separate constraints using the change
in specific heating rate times τ and acceleration times τ. Retain
the full coupled chemistry test including reverse rates. In an
optically thick cell the energy exchange may be large even for
tiny δE. The estimated difference between two iterations alone
does not guarantee a bound on the remaining error. Without such
a bound, retain the full solve and use this screen offline.

## Explorer results

Open `?run=run95&view=lw-energy&step=451` for the peak local energy
fraction history. In each shell the browser computes the reciprocal of
Σ 10^(log Eᵢ − log E₃) using all six saved group energies. The peak
requires every shell to have complete data. The browser test checks
all 3,030 values at 375 and 1,280 px, each exported history maximum
and all 101 exported shells at step 451. The largest relative
difference from the checkpoints was 2.642 × 10⁻⁶. The test sets its
allowance from the Float32 spacing of the saved log energies.
At 451 the live phone view showed 2.30484447 × 10⁻¹⁴ versus
2.30484929 × 10⁻¹⁴ from the checkpoint. Refresh retained that step.

Appending the last profile to a local replay reused 1,558,228 profile
bytes and transferred 28,106 compressed bytes. The test checked the
derived results against a fresh load after an append, scalar change,
profile replacement and truncation. No extra bytes are stored for the
new derived field.

## Reproduce

Run from the verification checkout with Python 3.11+ and h5dump.

```sh
export PYTHONPATH=test:scripts
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection
tmp=$(mktemp -d)
(cd "$p" && shasum -a 256 -c steps.sha256)
tar -xJf "$p/steps.tar.xz" -C "$tmp"
python3 -B test/test_lw_slice.py
python3 -B test/lw_slice.py "$tmp/steps" "$tmp/lw.csv"
cmp "$p/lw.csv" "$tmp/lw.csv"
# With Node, Playwright and Chrome available
node test/explorer_lw_energy.cjs "$tmp/steps"
node test/explorer_append.cjs "$tmp/steps/export"
```
