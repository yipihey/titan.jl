# H₂ line powers in Run 100

Open `?run=run100&view=h2-power&step=1500` on a server with the live run.
At step 1500, summing the stored volume rates over the exact checkpoint
radii gives 515.85 L☉ of positive gas cooling and 0.058 L☉ of heating.
Shell 53 encloses half the cooling and shell 54 contributes 10.42%.
The return to the gas by continuum absorption is 0.775 L☉. The signed
gas loss already includes it. The pre-return exchange is the sum of the
signed loss and that return. The steady escaping line power is 515.79 L☉.
This identity tests the line accounting only. It does not establish
accuracy of the time-dependent continuum flux.

The [five frames](line-power.tar.xz) cover steps 1496–1500. The
[reference](power.csv) uses erg/s except for step and shell indices,
the dimensionless closure and peak fraction, and the outer radius in
solar radii. Gap is integrated signed gas loss minus the recorded line
escape. Even with exact radii, Float32 rates give a gap of −1.87 × 10²⁸
erg/s at step 1500. The display also reconstructs volumes from Float32
log radii. Neither gap measures the solver's reported closure.

Use Python 3.12 and h5dump from the checkout root. Supply the final
argument for the touch browser check with Node, Playwright and Chromium.
Omit it for the numerical comparison alone.

```sh
set -e
d=docs/verification/accretion-cost/wings/power
w=$(mktemp -d)
tar -xJf "$d/line-power.tar.xz" -C "$w"
PYTHONPATH=test:scripts python3 -B test/check_line_power.py "$w/slice" "$w/out" explorer/index.html
cmp "$d/power.csv" "$w/out/power.csv"
```

The browser test compares every shell against the checkpoint calculation
allowing for quantization of both faces. It checks missing samples, signed
return, the half-power selection, history fields and panel height.
The slice is an analysis record. Continue only from the managed run.
