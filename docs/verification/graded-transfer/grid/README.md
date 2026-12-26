# Resolving H₂ line transfer in the emitting envelope

Run 106 first passed 10¹³ hydrogen nuclei/cm³ at step 384. Half of
the unsigned line power comes from inside shell 54, and 90% from
inside shell 58. Run 107 refines only the first 36 shells.

With the [original fixed-profile method](../README.md), split
each shell into n radial pieces and use a annuli per piece. Keep
69 frequency bins and recompute all level populations. The 101-ray
baseline reproduced the saved populations exactly. The largest
absolute conservation gap was 4.19e−13 or less.

| Radial pieces | 1 annulus | 2 annuli | 4 annuli | 8 annuli |
|---:|---:|---:|---:|---:|
| 1 | 0 | −0.2372% | −0.3324% | −0.3670% |
| 2 | +0.0494% | −0.0801% | −0.1268% | −0.1428% |
| 4 | +0.0429% | −0.0144% | −0.0339% | −0.0403% |

Values are fractional changes in [escaping power](transfer.csv)
relative to 1.79353e36 erg/s. The last radial doubling at eight
annuli raises power by 0.1026% relative to the preceding result.
The last angular doubling at four radial pieces lowers it by 0.00644%.
With the ray count held at 1616, changing (2,8) to (4,4) raises
power by 0.1091%. The 3232-ray value happens to be near production,
but the changes along the two axes partly cancel. Their magnitudes
do not provide an error bound.

The largest [shell power](shells.csv) changes in those comparisons
occur at shells 52–53. The [pairwise differences](comparisons.csv)
give signed surface changes and unsigned profile differences divided
by the sum of absolute shell powers of the first configuration.
Changing n also changes ray positions. The equal-count pairs control
the number of rays only. This experiment holds the gas fixed and
cannot measure the response to a changed cooling profile.

Use the [same solver and inputs](../README.md) with a fresh OUT.

```sh
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/graded_transfer.jl "$TABLES" "$F" "$OUT" --grid 384
python3 -B scripts/check_graded_transfer.py "$OUT" --grid > "$OUT/comparisons.csv"
python3 -B test/test_graded_transfer.py
```
