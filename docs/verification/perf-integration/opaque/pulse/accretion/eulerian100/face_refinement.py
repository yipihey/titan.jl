"""Local fixed-profile refinement of inward self-gravity work, cgs."""
import csv
import math
import sys
from pathlib import Path

from gravity import G, graded_face, audit
from profiles import checkpoint


def fit(x, density):
    """Quadratic in volume coordinate fitted to three shell averages."""
    a, b, c, d = x
    left, middle, right = density
    # Divided differences of the cubic primitive.
    ab = (middle-left)/(c-a)
    bc = (right-middle)/(d-b)
    cubic = (bc-ab)/(d-a)
    return (left-ab*(a+b)+cubic*(a*b+a*c+b*c),
            2*(ab-cubic*(a+b+c)), 3*cubic)


def average(poly, a, b):
    p, q, s = poly
    return p + q*(a+b)/2 + s*(a*a+a*b+b*b)/3


def power_average(p, a, b):
    """Volume average of (r/r_face)^(-p), from dimensionless a to b."""
    width = math.log(b/a)
    integral = width if p == 3 else math.expm1((3-p)*width)/(3-p)
    return 3*a**(-p)*integral/math.expm1(3*width)


def power_fit(radii, density):
    """Monotone offset power law through three log-grid shell means."""
    width = math.log(radii[2]/radii[1])
    if any(not math.isclose(math.log(b/a), width, rel_tol=1e-11)
           for a,b in zip(radii, radii[1:])):
        raise ValueError("requires log grid")
    left, middle, right = density
    if not left > middle > right:
        raise ValueError("requires decreasing density")
    ratio = (middle-right)/(left-middle)
    if ratio == 1:
        raise ValueError("degenerate power fit")
    p = -math.log(ratio)/width
    base = middle - (middle-right)/(1-ratio)
    amp = (middle-base)/power_average(p, 1., radii[2]/radii[1])
    if min(base+amp*(a/radii[1])**(-p) for a in radii) <= 0:
        raise ValueError("nonpositive power fit")
    return base, amp, p


def mismatch(mass, radii, densities, speed, exact):
    """Return two additive parts of the fractional force-work mismatch."""
    if speed >= 0 or min(densities) <= 0 or exact <= 0:
        raise ValueError("requires positive density and inflow")
    l, r, h, _ = radii
    centers = [(a+b)/2 for a,b in zip(radii, radii[1:])]
    face = graded_face(densities, radii, centers, speed, 1)
    dl = 4*math.pi/3 * (r**3-l**3)*densities[0]
    dr = 4*math.pi/3 * (h**3-r**3)*densities[1]
    # Rewrite potential_jump to avoid subtracting two nearly equal potentials.
    jump = ((mass-dl)*(r-l)/l + (mass+dr)*(h-r)/h) / (2*r)
    target = (dl+dr)/2 * mass / (4*math.pi*r**4*jump)
    reconstruction = (face-exact)/target
    geometry = exact/target-1
    power = -speed*G*mass/r**2
    return reconstruction, geometry, power*(reconstruction+geometry)


def refine(data, j, factor, model):
    m, r, u, rho = data
    original = r[j-1:j+3]
    def volume(a):
        return (a/r[j])**3-1

    if factor == 1:
        local = original
    else:
        # Keep the interface and enclosed mass fixed. Divide log widths.
        l, mid, h, _ = original
        outer = mid*(h/mid)**(1/factor)
        local = [mid*(l/mid)**(1/factor), mid, outer,
                 mid*(h/mid)**(2/factor)]
    if model == "power":
        base, amp, p = power_fit(original, rho[j-1:j+2])
        d = [base+amp*power_average(p, a/r[j], b/r[j]) for a,b in zip(local,local[1:])]
        exact = base+amp
    elif model == "quadratic":
        poly = fit(list(map(volume, original)), rho[j-1:j+2])
        x = list(map(volume, local))
        d = [average(poly, a, b) for a,b in zip(x,x[1:])]
        exact = poly[0]
    else:
        raise ValueError(model)
    result = mismatch(m[j], local, d, u[j], exact)
    if factor == 1:
        for value, saved in zip(d, rho[j-1:j+2]):
            if not math.isclose(value, saved, rel_tol=1e-12):
                raise ValueError("shell mass mismatch")
        reference = -audit(*data, [j])[2] / ((m[j+1]-m[j-1])/2)
        if not math.isclose(result[2], reference, rel_tol=1e-8, abs_tol=1e-6):
            raise ValueError("native work mismatch")
    return result


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("step face model factor reconstruction geometry specific_heat_rate".split())
    for step in map(int, sys.argv[2:]):
        _, data = checkpoint(Path(sys.argv[1]), step, 209, ("m","r","u","rho"))
        for j in range(130, 135):
            for model in ("power", "quadratic"):
                for factor in (1,2,4,8,16):
                    writer.writerow([step, j+1, model, factor, *refine(data, j, factor, model)])
