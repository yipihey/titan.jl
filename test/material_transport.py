"""Rebuild selected face values with exact rational arithmetic on binary inputs."""
import csv
from fractions import Fraction
from math import pi, ulp
import sys


def reconstruct(row):
    r = Fraction(row["r"])
    c = [Fraction(row[f"c{i}"]) for i in range(4)]
    q = [Fraction(row[f"q{i}"]) for i in range(4)]
    assert c[0] < c[1] < r < c[2] < c[3]
    assert row["u"] != 0
    k, d, u = (1, 2, 0) if row["u"] > 0 else (2, 1, 3)
    a = (q[k]-q[u])/(c[k]-c[u])
    b = (q[d]-q[k])/(c[d]-c[k])
    if a*b <= 0:
        return q[k], q[k]
    dx = r-c[k]
    original = q[k]+dx*2*a*b/(a+b)
    # Equivalently a harmonic slope weighted by fractional centre distances.
    f = dx/(c[d]-c[k])
    graded = q[k]+dx/((1-f)/a+f/b)
    return original, graded


def samples(stream):
    data = {}
    for raw in csv.DictReader(stream):
        key = int(raw.pop("step")), int(raw.pop("j"))
        name = raw.pop("field")
        row = {k: float(x) for k, x in raw.items()}
        site = data.setdefault(key, {})
        assert name not in site
        site[name] = row
        lo, hi = sorted((row["q1"], row["q2"]))
        assert lo <= row["graded"] <= hi
        for method, exact in zip(("original", "graded"), reconstruct(row), strict=True):
            # Account for rounding in differences, harmonic slope and final sum.
            assert abs(row[method]-float(exact)) <= 16*ulp(max(abs(lo),abs(hi))), (key, name)
    for (step, j), site in data.items():
        assert site.keys() == {"rho", "energy", "Y_he3", "H2"}
        rho, e = site["rho"], site["energy"]
        for key in ("u","r","c0","c1","c2","c3"):
            assert all(x[key] == rho[key] for x in site.values())
        volume = 4*pi*rho["r"]**2*rho["u"]
        m0, m1 = (volume*rho[k] for k in ("original","graded"))
        a, b = (e[k]/3.828e33 for k in ("original","graded"))
        yield step,j,m0,m1,m0*a,m1*b,(m1-m0)*a,m1*(b-a)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("step","j","mdot_g_s","graded_g_s","adv_Lsun","graded_Lsun",
                     "density_delta_Lsun","energy_delta_Lsun"))
    writer.writerows(samples(sys.stdin))
