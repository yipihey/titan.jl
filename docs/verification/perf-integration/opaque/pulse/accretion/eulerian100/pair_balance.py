"""Offline TR-BDF2 test of pressure storage on frozen Run 113 shell pairs."""
import csv
from decimal import Decimal, localcontext
import math
from pathlib import Path
import sys

from cloud_acoustics import dual_mass, shell_volume
from cloud_prefix import file_digest
from compare import rows
from force_window import saved_frames
from profiles import checkpoint


def reference(a, left, right, g, p, times):
    """Solve for both absolute pressures and face velocity at 80 decimal digits."""
    with localcontext() as ctx:
        ctx.prec = 80
        a, left, right, g, p = map(Decimal, (a, left, right, g, p))
        gamma = 2 - Decimal(2).sqrt()
        beta = (1-gamma)**2 / (gamma*(2-gamma))

        def implicit(rhs, h):
            u, l, r = rhs
            v = (u + h*(a*(l-r)-g))/(1 + h*h*a*(left+right))
            return v, l-h*left*v, r+h*right*v

        u, l, r = Decimal(0), p, p
        for dt in times:
            h = Decimal(dt)*gamma/2
            mid = implicit((u+h*(a*(l-r)-g), l-h*left*u, r+h*right*u), h)
            rhs = tuple(x + beta*(x-y) for x, y in zip(mid, (u, l, r)))
            u, l, r = implicit(rhs, Decimal(dt)*(1-gamma)/(2-gamma))
        return complex((l-r)*a/g-1, u*(a*(left+right)).sqrt()/g)


def advance(state, phase):
    # z = (a Δp/g - 1) + i ωu/g obeys z' = i ωz.
    x = 1j*phase
    alpha = 1 - math.sqrt(0.5)
    return state * (1+(1-2*alpha)*x)/(1-alpha*x)**2


def experiment(a, left, right, g, p, times):
    if len(times) != 2 or not all(math.isfinite(x) and x > 0
                                 for x in (a, left, right, g, p, *times)):
        raise ValueError("expected positive finite coefficients and two steps")
    omega = math.sqrt(a*(left+right))
    support = g/a
    # Release from uniform pressure and zero velocity. Only change how the
    # first endpoint is carried into the second step.
    mid = advance(-1, omega*times[0])
    dp = (1+mid.real)*support
    dl = dp*left/(left+right)
    dr = -dp*right/(left+right)
    absolute = (p+dl)-(p+dr)
    target = reference(a, left, right, g, p, times)

    def difference(real):
        final = advance(complex(real, mid.imag), omega*times[1])
        return final-target

    errors = [difference(x) for x in (absolute/support-1, (dl-dr)/support-1, mid.real)]
    return (omega*times[0], support/math.ulp(p), abs(target),
            *(abs(e)/abs(target) for e in errors),
            abs(absolute/support-1-mid.real), abs(errors[0].imag)*g/omega)


def samples(root):
    steps = {int(s["step"]): s for s in rows(root/"solver.csv") if int(s["step"]) <= 71}
    previous = None
    for row in rows(Path(__file__).with_name("pressure_wave.csv")):
        step, k = int(row["step"]), int(row["k"])
        if step != previous:
            path, (r, rho) = checkpoint(root, step, 233, ("r", "rho"))
            digest = file_digest(path)
            _, _, f = next(saved_frames(root, step, step))
            previous = step
        if row["sha"] != digest or any(steps[i]["mode"] != "trbdf2" for i in (step+1, step+2)):
            raise ValueError("unexpected checkpoint or integrator")
        times = [float(steps[i]["dt_s"]) for i in (step+1, step+2)]
        area = 4*math.pi*r[k]**2
        a = area/dual_mass(dict(r=r, rho=rho), k)
        p = float(row["left"])
        b = [(5/3)*p*area/shell_volume(r[j], r[j+1]) for j in (k-1, k)]
        yield step, k, *experiment(a, *b, -f["mom_gravity"][k-1], p, times)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("step shell omega_dt support_ulp amplitude absolute_err increment_err centered_err force_err_g velocity_err_cms".split())
    writer.writerows(samples(Path(sys.argv[1])))
