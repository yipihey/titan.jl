# How much of the surface IR field is escaping radiation?

The net IR flux points outward in Run 100 at step 1204. The incident
hemisphere still dominates the scale of the problem. Its magnitude is
500.2623 erg cm⁻² s⁻¹ and the outward hemisphere exceeds it by only
1.4604 × 10⁻⁸ erg cm⁻² s⁻¹. The ratio is 2.92 × 10⁻¹¹. The gas moves
inward at 2.94748 km s⁻¹. Using the raw comoving flux of 0.02623 alone
would overstate the escaping signal by six orders of magnitude.

[Follow-up snapshots](followup.csv) at steps 1250 and 1324 still show
outward net IR. At 1324 the net estimate is 1.46053 × 10⁻⁸ erg cm⁻² s⁻¹
and the fractional energy excess in the last shell is 9.244 × 10⁻¹².
The coldest gas is 262.84 K. The gas, zone IR energies and half-chord
means remain above the background in both samples. These two extra
endpoints do not cover all intervening stages. The [accretion replay](../ionization/correction/interval/README.md)
also measures the effect of LW errors separately from incident IR.

The [light travel calculation](../ionization/angular/delay/README.md)
estimates where the net IR signal originated at step 1021 and checks
the effect of resolving its travel through the outer shells.

[Results](summary.csv) · [All endpoints and checkpoint hashes](survey.tar.xz) ·
[Checksums](inputs.sha256) · [Stage comparison](../../late/deuterium/transport/solver/arithmetic/energy/README.md)

* For the continuous 101-shell Run 100, check all 1,205 endpoints from
  initialization through step 1204. The coldest gas was 104.503 K at
  step 159. All IR shell energies and all saved inward and outward
  half-chord means were at or above the 54.5 K blackbody value.
* The same conclusions hold over the first 282 endpoints on 137 shells
  (Run 101, still collapsing) and the 715 endpoints of the separate Run
  99 branch from 1059 through 1773. Compare the runs at their stated
  steps only. The final times and centre temperatures differ.
* The first protostar flag at step 576 precedes step 1204 by 23.18 days.
  The centre-to-edge vacuum light time is 283.46 years. Subtracting that
  time from the clock at 1204 brackets the latest possible central
  emission between steps 310 and 311, when the centre was 913–922 K.
  Earlier emission and outer material can contribute. This causal
  comparison does not identify the origin of the numerical flux or
  certify the propagation speed of the implicit discretization.
  It applies to transient IR. H₂ line transfer uses a separate steady solve.

## Boundary and interpretation

For a constant isotropic background B, subtract B from intensity along
each ray. The incoming difference vanishes. Extinction χ contributes
−χB to the source for the difference, in addition to attenuating the
difference itself. Titan already uses this representation in the
transient sweep. It keeps the total field for the matter exchange.
A floor on either the gas temperature or the IR energy would leave
these saved endpoints unchanged. Intermediate and rejected states
are outside this survey. Clipping physical deficits adds unaccounted
energy in the [absorbing sphere](../../infrared-recovery/cloud/transfer/precision/ledger/README.md#can-a-uniform-floor-replace-the-incident-field).

Reconstruct the endpoint cloud-frame flux as F₁ + uE_bg + uf₁E₁,
with the fixed-band edge term zero at machine precision. Here u is
the boundary velocity and f₁ is the pressure factor from the saved
rays. The zero-contrast initial residual is −3.47 × 10⁻¹⁸ erg cm⁻² s⁻¹.
Treat signals near cancellation cautiously. These are endpoint estimates,
not time-integrated luminosities. The fractional excess uses both words
of E₁. The minimum ray contrast also includes its low word. The columns
outer_E2, outer_LW and peak_LW are high-word energies in erg cm⁻³.

At 54.5 K the 11.2 eV lower LW edge is about 2,385 kT. The direct CMB
contribution in that band rounds to zero. The maximum LW group energy
in Run 100 reaches 1.62 × 10⁴ erg cm⁻³ by step 1204 while the surface
value is 1.85 × 10⁻²⁶. A surface reading alone cannot bound local H₂
destruction. The [retry analysis](../ionization/retry/README.md)
isolates an interior gas energy check in the earlier window.

## Reproduction

Run in the verification checkout with Python 3.11 or later.

```bash
set -eo pipefail
d=docs/verification/accretion-cost/background
w=$(mktemp -d)
export PYTHONPATH=test:scripts
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/survey.tar.xz" -C "$w"
python3 -B test/check_cmb_surface_series.py "$w" "$w/summary.csv"
cmp "$w/summary.csv" "$d/summary.csv"
```

To regenerate the measurements, set R100, R101 and R99 to the managed
run directories in that order. H is the solver checkout at
`d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` and Z is
`ed0646adb224b9fc80e050593ab8b1f83b91307b`. Use Julia 1.12.6 and
h5dump. The optional source check verifies every digest and diagnostic
clock and independently reads selected HDF5 states.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
scan_cloud() {
    local files=() i
    for ((i=$4;i<=$5;i++)); do
        files+=("$3/ck/ck_$(printf '%09d' "$i").h5")
    done
    julia --project="$2" --startup-file=no --compiled-modules=existing -t1 -O1 \
        test/ir_surface_snapshot.jl --scan "${files[@]}" >"$w/new$1.csv"
    cmp "$w/new$1.csv" "$w/run$1.csv"
}
scan_cloud 100 "$H" "$R100" 0 1204
scan_cloud 101 "$Z" "$R101" 0 281
scan_cloud 99 "$H" "$R99" 1059 1773
python3 -B test/check_cmb_surface_series.py "$w" "$w/live.csv" "$R100" "$R101" "$R99"
cmp "$w/live.csv" "$d/summary.csv"
```

To check the [three preserved snapshots](followup.tar.xz) without
access to a managed run, use the same H checkout and environment.

```bash
tar -xJf "$d/followup.tar.xz" -C "$w"
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O1 \
    test/ir_surface_snapshot.jl --scan "$w"/ck/ck_00000{1324,1250,1204}.h5 \
    >"$w/followup.csv"
cmp "$w/followup.csv" "$d/followup.csv"
```
