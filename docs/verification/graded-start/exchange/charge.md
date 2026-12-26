# Sensitivity to hydrogen–deuterium charge transfer

The [atomic matrix audit](../dissociation/core/atoms.md) found a net
hydrogen ionization current almost exactly offset by isotope exchange.
How sensitive is that cancellation to the original rate data?

## Provenance

The forward and reverse charge-transfer coefficients in
[the v1 archive](https://github.com/yipihey/titan.jl/blob/28c56425/archive/julia/PopIIIMaterial.jl#L2054-L2081)
and in PrimordialNet.jl agree with Eq. 6 and Table 2 of
[Savin (2002)](https://arxiv.org/pdf/astro-ph/0109356).
They describe ground-state H and D. Titan applies them to its
neutral densities. The published separate fit errors are below
6% and 4% over 2.7–200,000 K. These bounds do not require the
ratio of the two fits to preserve the ordering of closely spaced
rates. At 30,000 K the present calculation columns of Table 1
give 1.22 and 1.23 in units of 10⁻⁸ cm³ s⁻¹. The ratio is about
0.992. The ratio of the analytic fits is about 1.016. Both fits
pass the individual checks in test_hd_rate.jl.

The v1 ionic HD pair also matches reactions 2 and 4 in Table 1 of
[Galli & Palla (2002)](https://arxiv.org/pdf/astro-ph/0202329).
Their discussion of reaction 4 specifies Gerlich's 30–600 K range.
The constant continuation above 10,000 K for the forward reaction is
a Titan policy. Neither the v1 implementation nor successful reproduction
of the fits establishes the hot reverse rate. The v1 neutral formation
join at 2,000 K has since moved to the overlap intersection. The
[partition and spin benchmark](spectrum.md) independently checks the
neutral equilibrium convention.

## Offline comparison

Keep the [two-stage ionization calculation](../dissociation/core/ions.md)
fixed except for the two charge-transfer coefficients. Use the three
printed Table 1 points at 25,000, 30,000 and 35,000 K. Interpolate
each direction separately in temperature and rate. Repeat in log
temperature and log rate. For a printed-precision sensitivity only,
shift the two columns in opposite directions by half their last
printed unit before linear interpolation. This explores rounding
of tabulated numbers. It does not estimate cross-section uncertainty.
The script rejects temperatures outside the bracket.

Across all 42 shell-stage records the linearly interpolated rates
give the following changes at the reaction evaluation point.

* D⁺ decreases by 0.00356–0.00384 per D nucleus (1.76–1.81% of the
  saved D⁺ fraction). Log interpolation changes the fractional
  response by less than 0.003 percentage points.
* H⁺ increases by 9.00e−8 to 9.69e−8 per H nucleus. The corresponding
  changes in H⁺ + (D/H) D⁺ cancel within 6e−37 in the 80-digit solve.
  This follows from the shared atomic coefficients and fixed molecules.
* The atomic contribution S x(H) − R x(H⁺) changes from positive
  to negative. It excludes exchange and cannot be read as the change
  in stored ions. For the upper ratio rounding trial its sign varies.
* The two extreme rounding trials together span about 1.13–2.42%
  reduction in D⁺. Even the upper ratio gives a reduction in all samples.

The interpolation is a sensitivity probe. A change in the charged
path by a few percent cannot reconcile its factor of nearly four
disagreement with the neutral path at these temperatures. This
experiment holds HD, H₂, thermal state, transport and atomic coefficients
fixed. It provides no estimate of integrated cooling or collapse time.
No production rate or live trajectory was changed.

## Reproduce

Run from the audit checkout with Python 3.11 or newer. The script reads
the checked-in stage captures and emits all four trials as CSV.

```sh
python3 -B scripts/graded_charge.py > charge.csv
python3 -B test/test_graded_charge.py
julia -t1 --project=. --compiled-modules=existing --startup-file=no test/test_hd_rate.jl
```

Fit and table are dimensionless forward/reverse ratios. The delta
columns compare stage endpoints. The eval columns apply θ to the
endpoint change, since the first stage evaluates the reaction at the
midpoint. Relative_D divides eval_D by the saved evaluation fraction.
Net_H and trial_H are atomic H sources per H nucleus in s⁻¹. Error
columns are the conditional storage residuals in abundance units.
