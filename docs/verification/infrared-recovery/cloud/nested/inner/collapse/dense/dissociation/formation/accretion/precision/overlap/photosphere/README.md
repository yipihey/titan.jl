# When the reported photosphere reaches the shock

In Run 104 the diagnosed shock moves from face 26 to 27 at step 1911.
The grey photosphere switches from face 28 to 27 twenty steps later.
These events have different causes. The photosphere is sampled at the
outermost grid face where the Rosseland optical depth integrated
inward exceeds 2/3. At face 28 that depth decreases from 0.667313 to
0.665698 between steps 1930 and 1931. The next sampled depth inward
is 5.257 at 1931. The emerging luminosity at exactly 2/3 remains
unresolved between those faces.

| Change from step 1930 to 1931 (L☉) | Radiation | Convection |
|---|---:|---:|
| At the selected photosphere | −13.60720 | +53.04955 |
| At fixed face 28 | −0.19578 | +0.00142 |
| From switching faces at 1931 | −13.41142 | +53.04814 |

At the shock itself the convective luminosity rises from 47.65 to
53.06 L☉ over the same step and reaches 296.34 L☉ by step 1948.
The large change in the selected value is primarily a sampling effect.
The sustained rise at face 27 requires a separate physical check.
The convective enthalpy flux at this face is internal energy transport.
It cannot be identified with the radiative power escaping the envelope.

## Physical limits

We replayed 87 accepted endpoints from 1862 through 1948. At each
of seven faces we recovered the original time-dependent convection
flux using the implemented heat capacity, density, temperature,
mixing velocity w and fractional temperature contrast θ. In this run
the flux factor A_c is one, α is 1.5 and θ = α (sup − loss)/2.
We checked both luminosities and the selected radius exactly against
the saved diagnostics. During the 18 samples with face 27 selected

* The inward gas speed is 1.88–2.52 times the mean of the adjacent
  parcel sound speeds, while w is 0.107–0.190 times that mean.
* The mixing length ℓ is 0.327–0.416 of the distance between the
  adjacent cell centers. The parcel renewal time ℓ/(2w) is 4.94–11.74
  times the local advection time ℓ/|u| at this fixed face.
* The linear fractional density deficit δθ is 0.192–0.280.
  The radiative loss frequency divided by the renewal frequency
  is 2.51 × 10⁻⁶ to 6.88 × 10⁻⁵.

The ratios quantify a concern about applying a local linear parcel
response across a broad, rapidly advecting shock. They do not establish
a cutoff. The transport equation includes advection and diffusion of w.
A comparison of times alone does not give the parcel history. The
[stage balances and time refinement](transport/README.md) show that
diffusion sustains the growth of w at face 27 during step 1948.
Spatial refinement remains necessary to interpret this transport.
No closure, state, gravity, opacity or time controls were changed.

[Face samples](faces.csv.xz) give the outer shell number k, radii,
lengths and spacing in cm, optical depths at k and k+1, signed powers
in L☉, temperatures in K, density, pressure and specific heat in cgs,
speeds in cm/s, rates in s⁻¹, accelerations in cm/s² and outward mass
flux in g/s. [Photospheres](photospheres.csv) and [changes](changes.csv)
give seconds since step 1862, face selections and powers in L☉.
The velocity and flux samples are instantaneous endpoint values.

## Explorer and verification

In the photosphere section select **Convection · fixed radius** or
**Convection · face switch**. The direct view is
`?run=run104&view=photosphere-convection&step=1931` on the live explorer.
The history export includes the signed change, both contributions and
the rounding bound. The fixed radius is the larger of the two selected
radii. At a single face switch we recover the neighboring face power
as twice the intervening shell mean minus the measured face power.
Contributions within Float32 rounding uncertainty and jumps spanning
several shells leave gaps. The bound covers export rounding only.

At 375 pixels the replay and history CSV agreed with the full precision
face values for both channels over all 86 intervals. At the switch
the respective reconstruction bounds were 8.03 × 10⁻⁷ and 3.17 × 10⁻⁶ L☉.
With Playwright available, pass the local Run 104 explorer URL in BASE.

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/photosphere
(cd "$d" && shasum -a 256 -c checksums.sha256)
node test/explorer_photosphere.cjs "$BASE" "$d/photospheres.csv" run104
```

For a full rebuild use the [Run 104 project and data](../optical/README.md)
with Julia 1.12, Python 3.12 and HDF5 tools. Run from the verification checkout.

```sh
export PYTHONPATH=test:scripts
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
w=$(mktemp -d)
python3 -B - "$RUN104" "$w/input" <<'PY'
from cloud_slice import _copy_interval
from pathlib import Path
import sys
_copy_interval(Path(sys.argv[1]),1862,1948,Path(sys.argv[2]),1862,None)
PY
cmp "$w/input/pin/prefix.sha256" "$d/inputs.sha256"
(cd "$w/input/pin" && shasum -a 256 *.csv) | cmp - "$d/ledgers.sha256"
julia --project="$D" --compiled-modules=existing --startup-file=no -t1 -O2 \
    test/shock_parcels.jl "$LIT" "$w/input" "$w/medium" 1862 1948 24 30
xz -T1 -dc "$d/faces.csv.xz" | cmp - "$w/medium/faces.csv"
python3 -B test/check_shock_parcels.py "$w/input" "$w/medium/faces.csv" "$w/out"
cmp "$w/out/photospheres.csv" "$d/photospheres.csv"
cmp "$w/out/changes.csv" "$d/changes.csv"
```
