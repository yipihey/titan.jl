# A Lyman–Werner flux consistency check for Run 66

At step 67 the outer face of shell 65 has a measured flux of
+2.8565 × 10⁻¹⁶ erg cm⁻² s⁻¹. The instantaneous thin equation
requires −3.8256 × 10⁻²¹ in those units. The sign differs. The
magnitude exceeds c times the larger adjacent energy density by
a factor of **355.03**. This is a numerical inconsistency in the
saved state. It does not measure a propagation speed.

## Scope

At each [verified endpoint](index.csv), recompute the angular
moment and the group 3 flux row with the archived boundary,
material and collision-induced absorption tables. This band spans
11.2 to 13.58993546844375 eV. Include only interior faces whose
thin-limit weight is exactly one. On these faces the equation
contains no time derivative. Group 1 uses a different transport
equation and is excluded. No field is evolved or reset.

The [face table](faces.csv.gz) uses one-based indices. Face j is the
outer edge of shell j−1. Positive flux is outward. For angular
moment h = H/J the upwind energy E is taken from the left shell
when h ≥ 0 and the right otherwise. Write B for the velocity times
the bath dipole. The flux target is c h E − B. The solver's raw
row equals the face area times ((F + B)/c − h E). The diagnostic
checks that expression for exact agreement with each raw residual.
The viewer shows signed powers on probe and CSV export. The
luminosity plot displays magnitudes on a logarithmic axis.

* The necessary bound is |F + B| / (c max(E left, E right)) ≤ 1
  since |h| ≤ 1. A smaller ratio alone does not establish agreement.
  Zero denominators are missing.
* The scaled flux error is |F + B − c h E| divided by
  max(c E left, c E right, |F|, |B|). All terms zero gives zero.
  The largest value is 1.005 at step 93, face 44.
* The absolute luminosity error is the magnitude of the same flux
  difference times face area, evaluated before Float32 rounding.
  Its maximum is 3.5233 × 10²³ erg s⁻¹ at step 74, face 91.

## Consequences

The [step history](summary.csv) contains 10,956 eligible faces in
120 snapshots. There are 20 violations of the necessary bound.
Thirteen occur at step 67, two at 80, one at 84, three at 93 and
one at 95. The number of eligible faces falls from 99 to 71.
Unmeasured faces are gaps in both the profiles and the audit.

For context the largest absolute net Lyman–Werner H₂ rate divided
by the sum of absolute net rates over the six recorded H₂ channels
is 4.51 × 10⁻⁶ at shell 100 of step 20. The calculation reconstructs
the signed rates from their separate mantissas and exponents.
The channel includes the reverse reaction. This check does not
bound the time-integrated error, the separate forward and reverse
rates or the importance of radiation from a future protostar.
Do not clip fluxes at c E or overwrite the accepted solution.
A coupled correction must satisfy both energy and momentum.

## Reproduction

Use the [parent instructions](../README.md#reproduction). The
[exporter](../../../../../../../../scripts/stream_lw.jl) validates
each bundle and the [packer](../../../../../../../../scripts/pack_stream_frames.py)
checks the exact checkpoint digest, both clock words, face order
and target calculation. The [archive test](../../../../../../../../test/check_stream_frames.py)
also checks the shell areas and both adjacent energies against the
original profiles. Where both faces qualify it checks the previous
cell-centered group luminosity in solar units. The [browser test](../../../../../../../../test/explorer_ir_stream.cjs)
opens step 67 on both layouts and checks the signs in the export.
Append `&view=lw&step=67&zone=65` to the viewer URL after the run
selector to open this example.
