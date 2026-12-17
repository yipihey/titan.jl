# Formation of a molecular centre

[Run 92](run92.csv) · [Crossings](run92-crossings.csv) · [Run 88](run88.csv) · [Earlier crossings](run88-crossings.csv) · [Gas check](checked.csv) · [Additional checkpoints](molecular.tar.xz)

Run 92 continues the [checked angular solver lineage](../../lw-predictor/origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/managed/README.md)
from 3 Myr. The central fraction of hydrogen nuclei in molecules first
exceeds one half in the saved step 117 profile. Steps 0–65 had a maximum
of 0.001412 or less. The new audit covers every step from 65 to 117.
This is a chemistry milestone during collapse. There is no identification
of a stellar surface or a protostar from this test.

| Central quantity | Step 116 | Step 117 |
| --- | ---: | ---: |
| Age from initialization (yr) | 4,351,254.23 | 4,351,289.65 |
| Gas density (g cm⁻³) | 1.146e-13 | 1.451e-13 |
| Hydrogen nuclei (cm⁻³) | 5.137e10 | 6.502e10 |
| Temperature (K) | 919.02 | 945.39 |
| Hydrogen nuclei in H₂ | 0.48981 | 0.54392 |
| Neutral binding power / H₂ line loss | 0.93581 | 0.93592 |

At step 117 the first 50 complete shells have molecular fraction ≥ 0.5.
Shell 50 has 0.51240 and shell 51 has 0.49371. The outer face of shell
50 is at 5.078e14 cm. All gas inside that face contributes to the
0.03725 solar masses reported. Integrating density times the exact
spherical shell volume reproduces that mass. The shell count can
change rapidly and the threshold radius is quantized by the mesh.

## Rates and energy

At step 117 neutral three-body reactions and their reverse give a net
central rate of 1.65153 molecules cm⁻³ s⁻¹, compared with 1.65209 from
all six channels. The ratio to the independent forward calculation
in [cloud_chemistry.py](../../../../scripts/cloud_chemistry.py) stays
within 4.53e-8 of one over this Run 92 segment. That agreement checks
these neutral, low-temperature inputs. Reverse reactions can change
the net rate later. The maximum shell discrepancy between the sum of
the six recorded channels and the recorded net is 1.13e-7 of the sum
of channel magnitudes. Profile rate mantissas have Float32 precision.

The binding diagnostic uses 4.478007 eV per net neutral formation
event. The energy is already present in the equation of state. No
additional heat source is applied. The ratio over the cloud uses
two integrated signed powers and reaches 0.647 at this endpoint.
The net line loss is 4.91e35 erg s⁻¹. The escaping line energy
integrated with the saved TR-BDF2 weights from 3 Myr is 2.017e47 erg.
Both held and escaped energy were reconstructed for each step.
The maximum recorded line coupling defect was 9.90e-7 or less.
The largest sampled unshielded LW forward rate times its step was
6.21e-8 or less. These endpoint rates omit transport and cannot give
the entire change in molecular fraction.

## Sensitivity to the solver

Run 88 crossed one half between steps 177 and 178 at ages
4,351,198.95–4,351,236.04 yr. These sampling brackets do not overlap
those of Run 92. For orientation only, linear interpolation of each
temperature and time against central fraction between the two samples
gives 927.9 and 924.0 K and a delay of 61.7 yr in Run 92. This is
neither a timing uncertainty bound nor a comparison at equal clock.
Run 88 lacks the later gas closure check and has documented weak
radiation errors. The independent gas-checked control ends earlier
in density in this archive. No states were exchanged.

From 3 Myr through the respective upper samples Run 88 used 143,410
linear iterations and 759 H₂ transfers. Run 92 used 4,288 and 513.
Recorded step times including the first step in each segment were
6,870 and 1,606 s. Compiler costs, solver policy, selected timesteps
and physical durations differ. These figures describe the actual
work to each first detection.

## Reproduce

Verify and extract the [pressure archive](../README.md) first, using
the same work directory. The extension stores only the new Run 92
checkpoints, a fresh prefix manifest, ledger rows, index and binary
profiles through 117. Use the shared inputs and earlier checkpoints
from the parent archive. The resulting directories are for replay.

```bash
set -eo pipefail
d=docs/verification/pressure-precision/molecular
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xf "$d/molecular.tar.xz" -C "$work"
r="$work/molecular"
cp -R "$work/pressure/angular/ck/." "$r/ck/"
cp "$work/pressure/angular"/{Manifest.toml,boundary.toml,config.toml,provenance.json} "$r/"
audit=(python3 -B scripts/cloud_molecular_history.py)
"${audit[@]}" "$r" "$r/pin" | cmp - "$d/run92.csv"
"${audit[@]}" --crossings "$r" "$r/pin" | cmp - "$d/run92-crossings.csv"
o="$work/pressure/original"
"${audit[@]}" "$o" "$o/pin" | cmp - "$d/run88.csv"
"${audit[@]}" --crossings "$o" "$o/pin" | cmp - "$d/run88-crossings.csv"
c="$work/pressure/checked"
"${audit[@]}" "$c" "$c/pin" | cmp - "$d/checked.csv"
```

Test the phone layout and exported history with the viewer root URL.

```bash
node test/explorer_molecular.cjs "$URL?run=run92&step=117" "$d/run92.csv"
node test/explorer_molecular.cjs "$URL?run=run88&step=178" "$d/run88.csv"
```
