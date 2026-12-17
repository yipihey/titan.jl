# How much accuracy does weak Lyman–Werner radiation need?

[Main collapse through step 135](history135.csv) · [Tighter through 189](history189.csv) ·
[Equal-duration trials](replay.csv) · [Incremental archive](thermal.tar.xz)

The [later infrared audit](dissociation/README.md) identifies a shell 2
power violation in Run 74 at step 165 and tests a flux-matching method.

## Recommendation

Keep the embedded timestep estimator unchanged. Density won in every
isolated trial. Even the largest weighted LW energy error was below
4.05 × 10⁻¹³ against the controller limit of 1.2. The extra work comes
from continuing Newton iterations after all updates other than LW meet
tolerance. At later times the dominant cost shifts to recoupling the
H₂ cooling lines. The two sets of photons have different roles.

Use the influence of the LW field on the gas to judge provisional
accuracy. At each zone evaluate the existing forward photodissociation
coefficient with shielding set to unity. Multiplying that rate by the
full step estimates the destruction probability for weak irradiation.
A full step is conservative for a constant field during a shorter stage.
No endpoint estimate can exclude a pulse between samples.

On the two independently advanced histories, the largest such *endpoint*
estimate was 4.8495 × 10⁻⁷ at step 33. Summing the maxima gives
8.4573 × 10⁻⁶ and 8.0916 × 10⁻⁶ respectively. These sums combine
different shells, cover different endpoints and are diagnostics only.
The calculation in scripts/lw_budget.py uses the group width in Hz
and the native 1.38 × 10⁻¹² rate coefficient per unit J₂₁. The audit
checks every saved logarithmic band profile against the checkpoint.

## Four controlled replays

Each trial starts at the preceding checkpoint with fresh solver workspaces.
Use the accepted duration directly, including at step 83 where this
bypasses an earlier rejected proposal. Both parts of the clock match.
Each control recovered all physical fields, including the low IR parts.
For steps without an earlier rejection, h5diff also matched the full
checkpoint. Wall times are single observations, subject to compilation
and competing load. The work counts are more reproducible.

| Step | Method | Newton | GMRES | Transfers | Seconds | Max absolute H fraction in H₂ change | LW energy change / control peak |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 83 | control | 29 | 401 | 5 | 15.06 | 0 | 0 |
| 83 | provisional LW | 20 | 234 | 6 | 11.95 | 3.22e-15 | 0.906 |
| 97 | control | 32 | 555 | 5 | 21.96 | 0 | 0 |
| 97 | provisional LW | 20 | 295 | 7 | 13.77 | 3.20e-10 | 0.0130 |
| 116 | control | 50 | 596 | 17 | 30.64 | 0 | 0 |
| 116 | H₂ history | 45 | 536 | 15 | 27.09 | 3.65e-10 | 1.66e-8 |
| 116 | both | 41 | 505 | 15 | 26.21 | 3.65e-10 | 1.66e-8 |
| 123 | control | 67 | 697 | 26 | 40.53 | 0 | 0 |
| 123 | provisional LW | 66 | 689 | 26 | 40.05 | 2.22e-16 | 1.13e-14 |
| 123 | H₂ history | 51 | 513 | 19 | 29.69 | 2.69e-9 | 3.36e-7 |
| 123 | both | 50 | 505 | 19 | 29.68 | 2.69e-9 | 3.36e-7 |

The provisional path (prefix **p**) applies the [earlier guard](../README.md)
only inside the H₂ outer iteration. Every other update must already pass.
The unshielded exposure, heat, impulse and energy residual in gas units
must each be below the stricter of the Newton and H₂ tolerances (10⁻⁶).
The provisional weighted LW update ceiling of 10⁻³ assumes quadratic
convergence. This assumption still needs testing. Full residual and
rescue checks remain active. The first small line defect ends provisional
work for the stage. A weak or predicted pass cannot be the accepted
solve. Step 83 vetoed a candidate with exposure 3.14 × 10⁻⁶.

**The weak band itself remains uncertain.** Despite the ordinary final
test, step 83 moved the energy maximum from zone 8 to 20. Peak energy
fell from 4.29 × 10⁻²⁴ to 2.12 × 10⁻²⁴ erg cm⁻³. The maximum absolute
energy difference times the unshielded conversion and duration was
9.15 × 10⁻⁹. Neither solution establishes the true weak field. Before
enabling this strategy, test accumulated exposure across restarts,
irradiation fronts and an independent transfer reference. Require a
full retry when illumination or any gas coupling exceeds its budget.
Keep the stellar, thermalized and externally illuminated paths strict.

The H₂ history predictor (**3**) uses up to three preceding formal fields
within one stage. A least-squares solve minimizes the signed, scaled
thermal defects over affine combinations of those samples and the
current field. Apply the same coefficients to escape probabilities,
radiation intensities and absorption per unit gas mass. Keep the newest
ortho seed. Reject invalid fields or unresolved singular directions
and fall back to the usual secant predictor (**1**). The numerical rank
cutoff scales with matrix dimension, roundoff and the leading singular
value. All accepted stages use a fresh field and the ordinary local
thermal and global energy checks. The largest relative change in
step-integrated escaping line energy across the table was 3.06 × 10⁻⁸.
This predictor still needs a sequence of coupled steps with retries and
refinement. Both experiments are offline. The solver in the ongoing runs
is unchanged.

## Ongoing collapse and explorer

Run 74 first exceeded 99% of central H nuclei bound in H₂ at step 135,
with ρ = 2.0902 × 10⁻¹¹ g cm⁻³ and T = 1484.2 K. The tighter Run 75
reached 3.1380 × 10⁻¹³ g cm⁻³ and 1039.8 K by step 189. These stops
are at different physical times. The maximum absolute mass residual
relative to initial gas plus inflow was below 2.36 × 10⁻¹⁵. Both
lineages still have zero convective velocity and have yet to establish
a protostar or a converged collapse time.

At 10⁻¹⁴ g cm⁻³, steps 103–104 and 162–163 bracket the first observed
upward crossings within the two 3 Myr branches. Subtracting opposite
time endpoints puts the tighter crossing 2394–2685 Julian years later,
rounded. This range describes sampling alone. The explorer displays the
same comparison with ?run=run74&compare=run75&density=1e-14 on the
live catalog. Its profile overlay still uses the nearest density. The
crossing CSV includes the two stored endpoints from each valid segment.

## Reproduce

Follow the [parent guide](../README.md) through extracting collapse.tar.xz
in a fresh directory. Keep its root, out, IR and LIT variables. The
additional archive layers updated ledgers, binary frames, later checkpoints
and isolated trial outputs on that copy. Never extract into a running job.

```sh
set -eo pipefail
export PYTHONPATH=scripts
here="$out/thermal"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/thermal.tar.xz" -C "$root"
python3 -B scripts/native_collapse.py --lw "$root/z71" "$root/z71-1M" "$root/z71-3M" \
    "$root/z71-collapse" | cmp - "$here/history135.csv"
python3 -B scripts/native_collapse.py --lw "$root/z71-fine" "$root/z71-fine-3M" \
    "$root/z71-fine-collapse" | cmp - "$here/history189.csv"
python3 -B test/check_native_line_history.py "$root" | cmp - "$here/replay.csv"
```

For fresh runs change the parent guide's final two step budgets from
43 and 57 to 70 and 100. Check the selected clocks and states before
replaying. To repeat the trials on the archived histories instead,
use this separate copy after verifying the tables above.

```sh
trial=$(mktemp -d)
cp -R "$root/z71-collapse" "$trial/z71-collapse"
cp -R "$root/z71/source" "$trial/z71-collapse/source"
root="$trial"
```

For either input, use single-threaded Julia and BLAS as in the parent
guide. The observer checks the solver source against the archived copy.
Fresh timings will differ.

```sh
mkdir "$root/pass"
julia --startup-file=no --project="$IR" --compiled-modules=existing -e '
include("test/native_line_history.jl")
root,lit,out=ARGS[1:3]
install_trial(root)
for row in ARGS[4:end]
    step,methods...=split(row,",")
    Base.invokelatest(run_trial,root,lit,joinpath(out,"step"*step),step,methods...)
end' "$root/z71-collapse" "$LIT" "$root/pass" 97,1,p1 123,p3,3,1,p1 116,p3,1,3 83,p1,1
python3 -B test/check_native_line_history.py "$root"
```

The mobile comparison test takes the base URL including its trailing
slash. Use a catalog with these two segments and Playwright with Chrome.

```sh
node test/explorer_crossings.cjs "$base_url" run74 run75
```
