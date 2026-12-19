"""Test the initial buoyancy sign using exported cloud diagnostics, in cgs."""
import csv
import math
from pathlib import Path
import sys


def rows(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream)


def samples(folder, table):
    result = {}
    for row in rows(folder / (table + ".csv")):
        key = int(row["step"]), int(row["zone"])
        if key in result:
            raise ValueError(f"duplicate {key}")
        result[key] = {k: float(v) for k, v in row.items()}
    return result


def relative(ap, contrast):
    # rho_ambient/rho_parcel = exp(contrast). Equal gravitational
    # accelerations cancel when comparing the two at the same location.
    return ap * math.expm1(contrast)


def diagnostic(folder, dr, run):
    face, gas, props = (samples(folder, k) for k in ("faces", "energy", "response"))
    for step in range(1, max(s for s, _ in face) + 1):
        f = face[step, 83]
        x, y = (gas[step, i] for i in (83, 84))
        a, b = (props[step, i] for i in (83, 84))
        for s, p in ((x, a), (y, b)):
            assert f["time_s"] == s["time_s"] == p["time_s"]
            assert s["rho"] == p["rho"] and s["T_K"] == p["T_K"]
        area = 4 * math.pi * f["r_cm"]**2
        dm = (x["mass_g"] + y["mass_g"]) / 2
        ap = area * (a["gas_pressure"] - b["gas_pressure"]) / dm
        apt = area * (x["pressure"] - y["pressure"]) / dm
        logd = math.log(y["rho"] / x["rho"])
        logp = math.log(b["gas_pressure"] / a["gas_pressure"])
        logtot = math.log((b["gas_pressure"] + b["pressure"]) /
                          (a["gas_pressure"] + a["pressure"]))
        full = logd - logtot / ((a["gamma"] + b["gamma"]) / 2)
        # Titan's original source coefficient, separate from
        # its radiative loss, turbulent damping and spatial transport.
        drive = f["g"] * f["ell"] * full / (8 * dr)
        assert math.isclose(drive, f["a"]**2 * f["sup"] / f["ell"],
                            rel_tol=1e-12)
        gamma = (x["cs"]**2*x["rho"]/a["gas_pressure"] +
                 y["cs"]**2*y["rho"]/b["gas_pressure"]) / 2
        material = logd - logp/gamma
        ideal = logd - logp/(5/3)
        record = dict(run=run, step=step, time_s=f["time_s"], T83=x["T_K"],
                      T84=y["T_K"], g=f["g"], ap=ap, ap_with_turb=apt, support=ap/f["g"],
                      logd=logd, logp=logp, full=full, drive=drive,
                      gamma=gamma, material=material, ideal=ideal,
                      gravity_full=f["g"]*full/dr, pressure_full=ap*full/dr,
                      gravity_material=f["g"]*material/dr, pressure_material=ap*material/dr,
                      relative_acc=relative(ap, material),
                      sound_s=2*dr/(x["cs"]+y["cs"]))
        assert all(map(math.isfinite, record.values()))
        yield record


def initial(folder):
    for grid in ("log", "smooth"):
        states = list(rows(folder / "pressure" / (grid + ".csv")))
        forces = list(rows(folder / (grid + ".csv")))
        assert not forces.pop()["pressure_cm_s2"]  # prescribed inflow
        for x, y, f in zip(states[:-1], states[1:], forces, strict=True):
            assert x["shell"] == f["face"]
            d = math.log(float(y["rho"])/float(x["rho"]))
            p = math.log(float(y["p"])/float(x["p"]))
            ap = float(f["pressure_cm_s2"])
            g = -float(f["g_dm_cm_s2"]) - float(f["g_gas_cm_s2"])
            contrast = d - p/(5/3)
            yield dict(grid=grid, face=f["face"], r_pc=x["r_pc"], g=g, ap=ap,
                       support=ap/g, logd=d, logp=p, ideal=contrast,
                       gravity_term=g*contrast, pressure_term=ap*contrast)


def write(path, records):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def main(base, destination):
    assert relative(0., 0.25) == relative(2., 0.) == 0.
    for ap in (-1., 1.):
        for contrast in (-0.25, 0.25):
            assert relative(ap, contrast) * ap * contrast > 0
    table = list(rows(base / "drivers/transfer.csv"))
    dr, = {float(r["dr"]) for r in table}
    original = list(diagnostic(base, dr, 36))
    paired = list(diagnostic(base / "drivers/detachment/evolution", dr, 41))
    assert len(original) == 69 and len(paired) == 33
    for r, t in zip(original, (t for t in table if t["mode"] == "gas_frozen"
                               and t["background"] == "material"), strict=True):
        assert r["step"] == int(t["step"])
        frozen = r["logd"] - r["logp"]/float(t["gamma"])
        assert math.isclose(frozen, float(t["A"]), abs_tol=1e-14, rel_tol=1e-12)
        r["pressure_frozen"] = r["ap"]*frozen/dr
    destination.mkdir()
    write(destination / "history.csv", original + paired)
    write(destination / "initial.csv", list(initial(base / "initial")))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
