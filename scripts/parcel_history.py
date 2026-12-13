"""Finite parcel response at prescribed speeds from Titan's face histories.

This is a diagnostic, independent of the solver. Positive flux is outward.
Run from the checkout root with cloud and stellar CSV inputs, respectively.
"""
import csv
import math
from pathlib import Path
import sys


def response(value, source, decay, dt):
    """Exact update of d(value)/dt = source - decay*value at fixed coefficients."""
    if dt < 0 or decay < 0:
        raise ValueError("Negative duration or loss rate")
    x = decay*dt
    weight = -math.expm1(-x)/x if x else 1.
    return math.exp(-x)*value + source*(dt*weight)


def coefficients(f):
    """Recover the driving gradient and radiative speed scale B = 2Ua."""
    w, ell, a, g, delta = (f[k] for k in ("speed", "ell", "a", "g", "delta"))
    if min(ell, a, g, delta, f["cp"], f["rho"], f["T"]) <= 0 or w < 0 or f["U"] < 0:
        raise ValueError("Expected positive thermodynamic scales and nonnegative speed")
    B = 2*a*f["U"]
    # a^2 = ell^2 g delta / (8 H_P). Recover sup/H_P from observed values.
    grad = 8*(a/ell)**2*f["sup"]/(g*delta)
    flux_scale = f["rho"]*w*f["cp"]*f["T"]
    theta = grad*ell/2 - 4*B*w/(g*delta*ell)
    power_scale = 4*math.pi*f["r_cm"]**2*flux_scale
    # Compare before cancellation, allowing roundoff in rebuilding a and g.
    gross = abs(grad)*ell/2 + 4*B*w/(g*delta*ell)
    for name, scale in (("flux",flux_scale), ("power",power_scale)):
        if abs(f[name] - scale*theta) > 64*math.ulp(1.)*scale*gross:
            raise ValueError(f"Cannot reproduce {name} at {f['step']}, {f['zone']}")
    return dict(drive=w*grad, density_drive=w*grad*delta, decay=2*(w+B)/ell,
                renew=2*w/ell, radiation=2*B/ell, theta=theta, power_scale=power_scale,
                adiabatic=grad*ell/2, acceleration=g*delta*theta/4)


def data(path):
    result = {}
    with path.open() as file:
        for raw in csv.DictReader(file):
            f = {k:float(raw[k]) for k in ("step","zone","time_s","r_cm","rho","T","cp",
                                          "delta","g","speed","ell","a","U","sup","flux","power")}
            if not all(math.isfinite(x) for x in f.values()):
                raise ValueError("Nonfinite data")
            face, step = int(f["zone"]), int(f["step"])
            rows = result.setdefault(face, {})
            if step in rows or face!=f["zone"] or step!=f["step"]:
                raise ValueError("Bad face or step")
            rows[step] = f
    if not result or len({tuple(sorted(v)) for v in result.values()}) != 1:
        raise ValueError("Missing face records")
    return result


def replay(records, n):
    """Interpolate the source and decay rates linearly in elapsed physical time.

    Compare carrying fractional temperature contrast and carrying log density
    contrast. For a fixed expansion coefficient delta they are identical.
    """
    if n<1:
        raise ValueError("Positive subdivision count required")
    previous = None
    theta = deficit = travel = damping = measured = heat_t = heat_d = 0.
    largest = 0.
    for step,f in sorted(records.items()):
        c = coefficients(f)
        largest = max(largest,abs(c["adiabatic"]))
        if previous is not None:
            prev, p, prev_t, prev_d = previous
            dt = f["time_s"]-prev["time_s"]
            if step != prev["step"]+1 or dt<=0:
                raise ValueError("Discontinuous time history")
            for i in range(n):
                x = (i+0.5)/n
                decay, drive, rho_source = ((1-x)*p[k]+x*c[k] for k in ("decay","drive","density_drive"))
                theta = response(theta,drive,decay,dt/n)
                deficit = response(deficit,rho_source,decay,dt/n)
            travel += dt/2*(p["renew"]+c["renew"])
            damping += dt/2*(p["radiation"]+c["radiation"])
            measured += dt/2*(prev["power"]+f["power"])
        power_t = c["power_scale"]*theta
        power_d = c["power_scale"]*deficit/f["delta"]
        if previous is not None:
            heat_t += dt/2*(prev_t+power_t)
            heat_d += dt/2*(prev_d+power_d)
        previous = f,c,power_t,power_d
        row = dict(step=step,zone=int(f["zone"]),time_s=f["time_s"],speed=f["speed"],
                   travel=travel,damping=damping,memory=math.exp(-travel-damping),
                   theta_adiabatic=c["adiabatic"],theta_bound=largest*(-math.expm1(-travel)),
                   theta_tdc=c["theta"],theta=theta,delta_theta=f["delta"]*theta,
                   theta_density=deficit/f["delta"],power=f["power"],power_t=power_t,power_d=power_d,
                   heat=measured,heat_t=heat_t,heat_d=heat_d,
                   drive_tdc=c["acceleration"],drive_t=f["g"]*f["delta"]*theta/4,
                   drive_d=f["g"]*deficit/4)
        if not all(math.isfinite(x) for x in row.values()):
            raise ValueError("Nonfinite response")
        yield row


def compare(source,output,n):
    history = data(source)
    with output.open("x") as file:
        writer = None
        for zone,records in sorted(history.items()):
            for row in replay(records,n):
                if writer is None:
                    writer = csv.DictWriter(file,fieldnames=row,lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)


if __name__ == "__main__":
    compare(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
