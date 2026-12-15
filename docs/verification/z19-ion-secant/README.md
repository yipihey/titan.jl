# Run 63 from the initial z = 19 cloud

This calculation starts at zero from the [Run 60](../z19-gravity-time/README.md)
initial profile. It uses the same fitted core, 100 Eulerian shells,
20,000 solar masses of gas, static dark matter, coupled line transfer,
CIA, transient infrared group, gravity work and convection. There is
no restart from a different solver or from the separate diagnostic
chemistry trials. The numerical changes in solver
`7dafa1ed41e8c15c987782523e3d5d6bf12e268e` include the [production
direction correction](../z19-gravity-time/candidate/hot/helium/release/README.md),
the [H₂ secant predictor](../z19-gravity-time/candidate/hot/helium/step266/README.md)
and per-stage work accounting. The predictor is opt-in. Its final
gas solve must use an unmixed line field. No convergence threshold
or physical input was changed.

## Startup through 1,370.415 years

All 24 [checkpoints](startup/prefix.sha256) match Run 60 exactly
in the state and metadata groups. The only configuration difference
is `solver.h2_iteration = "secant"`. The independent [comparison](startup/paired.csv)
uses both parts of each clock and recomputes the integrated line
energies. The [first and last states](startup/states.csv) include
the chemical and radiation arrays. The maximum absolute temperature
difference between shells one and two during startup was
1.062 × 10⁻¹⁰ K. This measurement concerns startup only.

* All 23 accepted steps used TR-BDF2 with 177 Newton and 293 GMRES
  iterations and no retries. All [46 stages](startup/h2_stages.csv)
  used one gas solve. There were no predictions. The two [closure
  measures](startup/closure.csv) remained below 10⁻⁶.
* The integrated escaped H₂ energy was 3.3313 × 10⁴³ erg.
  The sum of absolute step energy imbalances was 6.214 × 10³⁵ erg.
  These equal the original startup results. They say little about
  the chemistry in the much denser hot core.
* [Step timing](startup/cost.csv) includes 304.3 s in the first
  step including compilation and 100.2 s in the next 22 on a shared
  host. Peak process RSS was 6.45 GB including compilation. These
  timings exclude initialization before the first step.
* At the first stop, a mobile browser checked 24 frames and all
  22 H₂ histories against the solver CSV files through the public
  route. This includes the new stage counts and thermal mismatch
  locations. The older Run 60 also passed the 12 available histories
  across 665 frames on loopback.

The [startup status](startup/status.toml) records an imposed time
target. A separate process continued from checkpoint 23. The
calculation is experimental. The [production checks](../z19-gravity-time/README.md)
still have four open failures and the [hot-core kinetic audit](../z19-gravity-time/candidate/hot/helium/sources/README.md)
shows why even a small global imbalance cannot validate net chemistry.

## Reproduction

Use the [Run 60 environment](../z19-gravity-time/README.md), one
Julia thread, one GC thread, single-threaded numerical libraries,
Julia 1.12.6 with existing compiled modules and optimization level 2.
Set S to the clean solver checkout above, Y to a fresh directory,
Z to the archived Run 60 and TABLES to the same v1 tables. Run
the checks from the verification checkout.

```bash
set -eo pipefail
"$S/bin/titan" run z19 --cloud-msun 20000 --nz 100 --rtol 0.005 \
  --compatible-gravity-work --h2-tables "$TABLES" --cia --transient-ir \
  --support-msun 72.48364088190752 --h2-iteration secant --every 1 --snap 1 \
  --steps 128 --wall 2400 --until 43247019539.667015 --out "$Y"
base=docs/verification/z19-gravity-time/startup
old=docs/verification/z19-density/startup
d="$OUT/ion-start"
python3 -B scripts/cloud_prefix.py "$Y" 23 "$d" --extend
python3 -B scripts/abn02_initial.py "$Y" | cmp - "$old/initial.csv"
python3 -B scripts/red_reversal.py "$Y" 23 --core --z19 > "$d/core.csv"
python3 -B scripts/cloud_cost.py "$d" 0 1 23 > "$d/cost.csv"
python3 -B scripts/cloud_line_budget.py "$d" > "$d/lines.csv"
python3 -B test/check_secant_cloud.py "$Z" "$base" "$Y" "$d" "$d/check"
"$S/bin/titan" resume "$Y" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 1024 --wall 14400 --until 2.840184e14
```

Use a new digest list for a repeat. Paths, timestamps, costs and
container hashes can change. The check uses numerical datasets,
ledger identities and work counts. For a stationary explorer
snapshot, use `node test/explorer_stages.cjs "$url" "$Y"` with a
link selecting this run, Playwright and Chromium.
