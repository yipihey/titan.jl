# Does the cloud see the z = 19 gravitational well?

Yes. The force includes gas gravity and the static dark matter distribution
from the solid blue line of [ABN02 Figure 2A](https://arxiv.org/pdf/astro-ph/0112088#page=4).
Panel B gives enclosed **gas** mass. Its use does not count the halo twice.
The paper also plots a later halo. Titan holds the original profile fixed.
Figure 2 presents mass-weighted radial summaries. A spherical reconstruction
cannot recover the original 3D forces or turbulent stresses.

## Quantitative checks

* Re-extracting the seven paths from the pinned PDF recovers the exact input
  CSV in all four runs. SHA-256 is
  `9c0e8b1689685886384a0f89903b48be048384238d49dd17dbb7b4714d516ee9`.
  The original axis calibrations are shared. The check verifies provenance,
  not the precision of digitization.
* All 37 DM radii and densities match the stored boundary after converting
  pc to cm and GeV/c² to grams. Integrate the log-linear density in each
  segment, using the innermost value 4.31548e−20 g/cm³ from 0.087561 pc
  to the origin. That unmeasured extrapolation encloses 1.793 M☉. No
  point mass is present. The potential independently evaluated from the
  interior mass plus the exterior shells agrees at every knot. It assumes
  vacuum beyond the last DM point near 201 pc, with zero at infinity.
* At 0.199673 pc the enclosed dark and gas masses are 12.958 and
  1.751 M☉. At 22.55 pc they are 72632.94 and 5658.45 M☉. The boundary
  at 22.55 pc prescribes a fixed inward mass supply of 112.15 M☉/Myr
  from 4πr²ρ|u|. Its long-term validity needs separate study.
* Reconstruct gas mass, shell densities, velocity, temperature and H₂
  from B, E, D and C. Check the adopted species seeds, total energy and
  flux of the comoving CMB, and boundary values. The assigned ionization,
  helium and deuterium seeds are assumptions. This check does not validate
  the reaction physics or individual radiation group fractions.
* Reconstruct gravity from shell volumes and densities plus the paper's
  halo, independently of the saved mass arrays. All 99 free faces agree
  at Float32 export precision in each snapshot below. The first face at
  zero and the prescribed outer inflow are excluded.

## Initial forces

[Log grid](log.csv) and [smooth grid](smooth.csv) use positive outward
accelerations. Support is the exported gas plus turbulent pressure
acceleration divided by the magnitude of gravity. The initial turbulent
velocity is zero. The net also includes radiation, viscosity and advection.

| Grid | Faces with zero pressure force | Inward pressure faces | Radius of strongest inward pressure (pc) | Support there |
|---|---:|---|---:|---:|
| Log | 77 | 78, 79, 83 | 0.35170 | −3.804 |
| Smooth | 76 | 77, 78, 82 | 0.32914 | −2.814 |

Dark matter supplies 92.39% of initial gravity inside its assumed uniform
core. The uniform gas core lacks an opposing pressure gradient over much
of this region. The pressure sign changes near the [density inversion](../)
survive both grids. These are possible sources of startup motion. The
observed infall does not require hydrostatic equilibrium.

The [pressure sensitivity study](pressure/) compares both gas
reconstructions, a mass-conserving pressure fit and the equal-time
convection control.

Run 38 is a fresh diagnostic without the stellar convection model.
All [48 field and component comparisons](initial-state.csv) to Run 36
have zero changes at step zero. The boundary and starting accelerations
match exactly. The relevance of stellar convection in this regime is open.

## Reproduce

Use Python 3.11+, h5dump and the [pinned PDF and Poppler version](../../../../../../../../../../../../../../z19.md).
Set HERE to this directory and RUN34, RUN36, RUN37, RUN38 to the managed
runs. The audit accepts additional step numbers for gravity verification
after the initial state. Numerical checks on reconstructed inputs allow
512 double-precision spacings for powers, differences and sums. This is
a roundoff check, independent of the physical accuracy of a plotted curve.

```sh
set -e
for run in "$RUN34" "$RUN36" "$RUN37" "$RUN38"; do
    python3 -B scripts/abn02_z19.py "$PDF" | cmp - "$run/source/data/abn02_z19_fig2.csv"
    cmp "$RUN36/boundary.toml" "$run/boundary.toml"
done
python3 -B scripts/abn02_initial.py "$RUN34" 242 320 | cmp - "$HERE/log.csv"
python3 -B scripts/abn02_initial.py "$RUN36" 69 | cmp - "$HERE/log.csv"
python3 -B scripts/abn02_initial.py "$RUN37" 1 120 178 | cmp - "$HERE/smooth.csv"
python3 -B scripts/abn02_initial.py "$RUN38" | cmp - "$HERE/log.csv"
python3 -B scripts/compare_cloud_states.py --no-convection "$RUN36/ck/ck_000000000.h5" \
    "$RUN38/ck/ck_000000000.h5" | cmp - "$HERE/initial-state.csv"
python3 -B -m unittest discover -s test -p 'test_cloud*.py'
```
