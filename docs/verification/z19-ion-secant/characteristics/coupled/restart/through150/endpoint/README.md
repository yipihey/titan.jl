# Repeat of the BDF starting estimate at Run 66 step 141

From the original [checkpoint at 140](../../through140/checkpoint-140/sha256)
the [same experimental LW solve](../../through140/endpoint/README.md)
accepted the entire 1.469139702 × 10⁹ s proposal and reached both
clock words of reference step 142. It changed neither the controller
nor the angular source. All eight [full-system checks](updates.csv)
following the fixed-material corrections succeeded. No trial state
was used to continue Run 66.

| Work and diagnostics at the same clock | Reference 141–142 | Trial 141 |
|---|---:|---:|
| Accepted steps | 2 | 1 |
| Newton retries | 1 | 0 |
| Newton iterations on accepted attempts | 104 | 57 |
| GMRES iterations across all attempts | 5,049 | 1,669 |
| H₂ transfers excluding cache hits | 13 | 10 |
| Adjusted absolute imbalance / H₂ escape | 3.59 × 10⁻⁷ | 2.00 × 10⁻¹⁰ |
| Peak LW energy density (erg cm⁻³) | 7.766 × 10⁻²² | 2.071 × 10⁻²² |

The [matched states](audit/matched.csv) differ in gas temperature
by at most 0.00597 K and in density by at most 2.40 × 10⁻⁵ relative
to the reference. H₂ escape increases by 5.93 × 10⁻⁵ in relative
terms. Both [thin-face checks](audit/band.csv) satisfy the necessary
bound, but the largest normalized flux mismatch falls from 6.55 × 10⁻⁵
to 3.01 × 10⁻¹¹. The peak LW energy density is 73.3% lower. The
[work ledger](audit/checked.csv) counts GMRES separately from the
dense restricted solves. No wall-time speedup follows from GMRES
counts alone.

## Repeat at the same two accepted durations

The [two half steps](half/steps.csv) both took 7.345698510631273 × 10⁸ s.
The two-word clocks match reference steps 141 and 142 exactly. All
[eight full-system checks](half.csv) passed. The revised solve used
80 Newton and 2,299 GMRES iterations without retries. The control
includes a rejected attempt, so the GMRES saving combines the
different starting estimate and the avoided retry.

At the [second shared clock](coincident.csv) the largest temperature
difference is 9.60 × 10⁻⁷ K. The H₂ fraction differs by at most
1.98 × 10⁻¹². The LW energy density differs by 73.33% of the reference
peak in shell 5. The absolute difference integrated over shell
volumes is just 1.78 × 10⁻¹² of total reference LW energy. The central
LW energy density in Run 66 is 2.903 × 10⁻²⁶ erg cm⁻³ compared with
2.071 × 10⁻²² erg cm⁻³ in the trial. The first face’s measured and
required powers in erg s⁻¹ are +0.724 and −23.579 for the original,
and +0.683574925 and +0.683574927 for the trial.

Changing only the trial subdivision produces a [maximum LW energy
change](profiles.csv) of 9.78 × 10⁻⁶ of the finer peak. Thus the large
local discrepancy is present even after matching the reference
durations. Agreement with the discrete angular equation does not
establish physical accuracy. In particular, [energy imbalance
relative to H₂ escape](audit-half/checked.csv) increases to
3.59 × 10⁻⁷ in two steps, nearly the original result. The very
small single-step imbalance does not persist under refinement.

## Independent adaptive test through the clock of 150

Starting at the unmodified Run 66 checkpoint 140, the
[experimental solver](adaptive/leg/steps.csv) covered 3.22608 × 10⁹ s
in five accepted steps. Only the first step was unconstrained.
The [clock audit](adaptive/audit/timing.csv) shows that the remaining
interval could not be expressed as a single Float64 duration on
three successive steps. The comparison driver halved that interval
each time. The final duration hit the target exactly. No solver
retries caused these reductions.

| [Work at equal elapsed time](adaptive/audit/checked.csv) | Run 66 | Trial |
|---|---:|---:|
| Steps | 10 | 5 |
| Newton rejections | 4 | 0 |
| Newton iterations on accepted attempts | 440 | 181 |
| GMRES iterations including retries | 19,323 | 5,243 |
| H₂ transfers | 65 | 30 |
| Sum of absolute energy imbalances / escaped H₂ energy | 2.155 × 10⁻⁷ | 2.212 × 10⁻⁷ |

The [matched states](adaptive/audit/matched.csv) differ by up to
0.00334 K in temperature and 2.59 × 10⁻⁵ in relative density.
Integrated H₂ escape increased by 35 parts per million. The peak
[thin-face flux mismatch normalized by peak LW energy](adaptive/audit/band.csv)
fell from 1.22 × 10⁻⁷ to 1.43 × 10⁻¹⁰. Local agreement across
timesteps still needs testing. The trial does not replace any part
of Run 66.

[Trial step timers](adaptive/leg/cost.csv) totalled 950 s including
408 s of reported compilation. Peak RSS was 7.13 GB. The
[reference timers](../leg/cost.csv) totalled 1,692 s with 0.19 s
of compilation after parent replay. These measurements include
different instrumentation and compilation costs.

## Reproduction

Start with the [stored archive commands](../README.md#reproduction)
and the pinned environment. Use fresh output paths. The native
bundles supply the angular state. The profiles alone cannot do so.

```bash
p="$v/endpoint"
ref="$OUT/read150"
cp -R "$a/checkpoint-140" "$v"/checkpoint-{141,142} "$ref/"
python3 -B test/check_lw_endpoint.py - "$p/trial" "$OUT/updates141.csv"
cmp "$p/updates.csv" "$OUT/updates141.csv"
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$ref" "$p/trial" \
    "$OUT/verified141" endpoint 142
diff -r "$p/audit" "$OUT/verified141"
```

To regenerate the trial, run the command below and repeat those
checks with `$OUT/endpoint141` in place of `$p/trial`.

```bash
"${j[@]}" scripts/cloud_lw_endpoint.jl "${inputs[@]}" "$ref" "$OUT/endpoint141" 141
```

Use `half="$p/half"` and omit the simulation command to check the
stored two-step trial. The dash in the profile check means only
two subdivision levels are available.

```bash
half="$OUT/half141"
"${j[@]}" scripts/cloud_lw_endpoint_refine.jl "${inputs[@]}" "$ref" "$half" 141 2
python3 -B test/check_lw_endpoint.py - "$half" "$OUT/half141.csv"
cmp "$p/half.csv" "$OUT/half141.csv"
"${j[@]}" test/check_lw_endpoint_series.jl "${inputs[@]}" "$ref" "$OUT/verified-half141" \
    141 "$p/trial" "$half"
diff -r "$p/audit-half" "$OUT/verified-half141"
python3 -B test/check_lw_convergence.py "$OUT/verified-half141" "$p/trial" "$half" - \
    "$OUT/profiles141.csv" "$v" "$OUT/coincident141.csv"
cmp "$p/profiles.csv" "$OUT/profiles141.csv"
cmp "$p/coincident.csv" "$OUT/coincident141.csv"
```

Use `leg="$p/adaptive/leg"` to check the archived trial and omit
the simulation command. The clock file must cover exactly steps
1–150 of the original reference.

```bash
cp -R "$v"/checkpoint-{143,144,145,146,147,148,149,150} "$ref/"
leg="$OUT/adaptive150"
"${j[@]}" scripts/cloud_lw_adaptive.jl "${inputs[@]}" "$ref" "$leg" 141 150 "$ref/steps.csv" reference
python3 -B test/check_lw_endpoint.py - "$leg" "$OUT/adaptive150.csv"
cmp "$p/adaptive/updates.csv" "$OUT/adaptive150.csv"
"${j[@]}" test/check_lw_endpoint_series.jl --adaptive "${inputs[@]}" "$ref" \
    "$OUT/verified-adaptive150" 141 150 "$p/trial" "$leg"
diff -r "$p/adaptive/audit" "$OUT/verified-adaptive150"
```
