"""Cross-check the archived pilot with the v1 Henyey efficiency equation.

python3 -B test/check_eddy_balance.py DIRECTORY
Pass the directory containing balance.csv and the corresponding pressure.csv.
"""
import csv
from decimal import Decimal as D, localcontext
from pathlib import Path
import sys


def rows(path):
    with path.open() as stream:
        for row in csv.DictReader(stream):
            yield {key: None if x == "missing" else D(x) for key, x in row.items()}


def check(directory):
    # The archived case uses alpha_mlt = 1.5, y = 1/3, unit TDC coefficients.
    alpha, sigma = D("1.5"), D("5.670374419e-5")
    count = positive = reversed_flux = 0
    worst = D(0)

    def compare(x, y, scale):
        nonlocal worst
        # A few dozen rounded Float64 operations including the printed
        # inputs. Measure cancellation against the gross terms, not their net.
        err = abs(x-y)
        if err > 64 * D(2)**-52 * scale:
            raise ValueError(f"step {r['step']} zone {r['zone']}: {x} != {y} at scale {scale}")
        if scale:
            worst = max(worst, err/scale)

    for r, p in zip(rows(directory/"balance.csv"), rows(directory/"pressure.csv"), strict=True):
        count += 1
        for key, original in (("step","step"),("zone","zone"),("kap","kap_zone"),
                              ("sup","sup_eq"),("flux","flux_eq"),("local_acc","acc_eq")):
            if r[key] != p[original]:
                raise ValueError(f"Different pilot input in {key}")
        a, w, s, rho, cp, T, ell, k = (r[key] for key in
            ("a","speed","sup","rho","cp","T","ell","kap"))
        compare(ell, alpha*p["H_eq"], ell)
        # Ludwig et al. (1999) A1 with Titan's f3 = 24 and f4 = 3.
        tau = k*rho*ell
        inv_B = rho*cp*(tau+3/tau)/(24*sigma*T**3)
        gamma = w*inv_B
        efficiency = gamma/(1+gamma)
        compare(2*r["U"]*a*inv_B, D(1), D(1))
        compare(r["loss_time_s"], ell*inv_B/2, r["loss_time_s"])
        compare(r["efficiency"], efficiency, efficiency)
        factor = rho*cp*T*alpha/2
        drive, loss = factor*w*s, factor*w*w/(a*a*inv_B)
        gross = abs(drive)+loss
        compare(r["flux"], drive-loss, gross)
        compare(r["at_speed_flux"], drive*efficiency, abs(drive*efficiency))
        # Difference between the two contrasts is proportional to local
        # acceleration, including drag, before advection or diffusion.
        diff = factor*w*ell*r["local_acc"]/(a*a*(1+gamma))
        compare(r["flux"]-r["at_speed_flux"], diff, gross+abs(diff))
        if s <= 0:
            if r["local_w"] is not None or r["local_flux"] is not None:
                raise ValueError("Unexpected positive local solution")
            continue
        positive += 1
        reversed_flux += r["flux"] < 0 < r["at_speed_flux"]
        # Solve A2 independently by bisection between zero and the lossless
        # upper limit. 200 halvings exceed the decimal precision used here.
        lo, hi = D(0), a*s.sqrt()
        for _ in range(200):
            v = (lo+hi)/2
            if v*(v+1/inv_B) < a*a*s:
                lo = v
            else:
                hi = v
        compare(r["local_w"], v, v)
        flux = factor*v**3/a**2
        compare(r["local_flux"], flux, flux)

    if not count:
        raise ValueError("Empty comparison")
    print(f"{count} faces, {positive} positive roots, {reversed_flux} reversals, "
          f"largest scaled discrepancy {worst:.4e}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 50
        check(Path(sys.argv[1]))
