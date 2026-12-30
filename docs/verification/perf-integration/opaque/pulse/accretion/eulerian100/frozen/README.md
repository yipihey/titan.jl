# Infrared response to a change in step duration

An offline test of the [step 7213 anomaly](../README.md#nonmonotonic-ir-error-before-the-pulse)
isolates a numerical source of repeated pulses. It does not establish
the correct coupled solution or validate a production change.

## Experiment

The [driver](../frozen_ir.jl) uses Titan 9dabf9be, the original screened
checkpoint and its verified tables. Gas, extinction, emission, scattering
source and the inputs to the moment flux calculation are frozen. Each
TR-BDF2 step evolves the four-column angular history with the solver's
native sweeps, midpoint extrapolation and BDF history. Where the angular
sweep alone determines the flux, that flux follows the sweep. Elsewhere
the lab flux uses the saved moments with updated pressure factors.
The diagnostic does not solve the time-dependent gas or moment rows.

[Response](base/response.csv) repeats eight durations from the same
initial state. The full column is the coupled calculation's error indicator.
The fixed column substitutes angular mean energies at the same shell with
the recorded weight and scale. This is not a new global maximum or an
independent controller decision. Each row gives energy densities in
erg/cm³ and dt in seconds. The minI column includes the bath and checks
both physical angular endpoints. The three switches enable downstream
flux matching, within-segment profile reconstruction and the remaining
storage correction. Controls omit selected operations in this offline
model only.

With all three enabled, all eight estimates fall on the same side of
the 1.2 limit as in the coupled run. Scores for 5182, 2591 and 37.64 s
are 0.431, 1.54 and 24.13 versus 0.604, 1.98 and 22.10. Without profile
reconstruction these outcomes persist. Without matching or storage
correction the 5182 s score rises to 44.9. Gas evolution is unnecessary
to reproduce this particular nonmonotonic response.

## Initial pulse and recurrence

[Partition](base/partition.csv) divides 5182.14917544759 s into 1 through
4096 equal steps. Peak is the largest positive increase in shell 131 IR
energy density above its initial value, including TR and final samples.
With storage correction active, the single step sees only 0.0000327.
At 2048 and 4096 steps it reaches 0.004862 and 0.004761, respectively,
at 16.66 and 17.19 s. This is about 2.9% of the initial 0.16505.
The finest two peaks still differ by about 2%. The large-step endpoint
in shell 131 differs from the finest by only 0.0063%, while shell 130
differs by 9.1%. Agreement in one shell can hide a storage error next door.

At the end of each partition, probe measures the change during a
2.5222503537796226 s step. Independently, long takes one more 5182 s
step from that same endpoint, and repeat measures the change over the
same short probe following long. The last two columns of interest are
changes in shell 131, in erg/cm³.

| 4096 subdivisions | Short probe | Long step change in shell 130 | Short probe after long step |
|---|---:|---:|---:|
| Original matching | −3.98e−13 | +0.01995 | +0.002037 |
| Original without storage correction | −1.22e−15 | −3.90e−13 | +3.05e−16 |
| Full matching with storage correction | −1.53e−15 | −1.85e−6 | −2.87e−9 |

Removing the storage correction breaks the link to conserved moment
fluxes. It only diagnoses the sensitivity. The [alternative](full.patch)
instead assigns the complete difference to outgoing rays at each
independently prescribed face. At fully tied faces the difference is
zero by construction. This uses the same prescribed flux and retains
the storage correction. The [initial peak](full/partition.csv) remains
0.004766 after 4096 steps. The repeated response decreases by about
seven hundred thousand times. For the original starting history the
[5182 s score](full/response.csv) rises to 2.44. The alternative cannot
justify accepting that step unchanged.

## Localization

[First-stage diagnostics](base/match.csv) use one-based face numbers.
Before and after are sweep luminosities before and after propagation
from smaller radii. Assigned is the additional increment launched here.
Lab is the prescribed luminosity. Unused is lab minus after minus assigned.
All four luminosities and the remainder use solar units. The shell
storage shift is the unused incoming luminosity less the outer-face
lab-minus-sweep difference, in cgs, divided by c V (χ + 1/h).
Here χ is extinction in cm⁻¹ and h is the TR implicit distance c γ dt/2.
The independent [tests](../test_frozen.py) recover the shifts and scores.

At the [finest partition endpoint](base/settled.csv), face 130 has
tie weight 0.36234. The unassigned difference is 0.536 solar luminosities
on the short probe and 0.531 on the long step. The outer face is fully
tied. As 1/h drops from 4.52e−11 to 2.20e−14 cm⁻¹, the first-stage
shift rises from 1.22e−5 to 0.01996 erg/cm³. With [full assignment](full/settled.csv)
the remainder there is at roundoff. This mechanism explains a
duration-dependent stored field in the prescribed experiment. Establishing
it in the coupled calculation requires dynamic moment solves, Jacobian
and conservation tests, and a start earlier than the pulse. The binary
choice in the diagnostic patch has not been validated near a changing
tie weight. Do not apply it to a production run.

## Reproduction

Use the one-thread environment and S, LIT and D from the parent directory.
Use a clean archive of 9dabf9be as SRC with docs/verification/abn02-manifest.toml
copied to Manifest.toml. Make a separate copy ALT before applying the
diagnostic patch. BASE and FULL must be fresh paths.

    (cd "$ALT" && git apply "$D/frozen/full.patch")
    julia --startup-file=no --gcthreads=1 --project="$SRC" --compiled-modules=existing "$D/frozen_ir.jl" "$S" "$D/precursor/onset/errors.csv" "$BASE" "$LIT"
    julia --startup-file=no --gcthreads=1 --project="$ALT" --compiled-modules=existing "$D/frozen_ir.jl" "$S" "$D/precursor/onset/errors.csv" "$FULL" "$LIT"
    PYTHONPATH=scripts python3 -B -m unittest discover -s "$D" -p 'test_*.py'

The screened worker yielded its core during step 7245. Keep that step
out of timing comparisons. Run 110 continued throughout.
