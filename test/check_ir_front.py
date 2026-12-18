"""Check Run 98 IR timestep and prescribed angular subdivision at shared clocks."""
import math
import sys
from itertools import product
from pathlib import Path

from check_hot_exchange_grid import grid_report
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, verify_same_start
from compare_projection_window import records, save

PARTS = (1, 2, 4, 8, 16)
SUBDIVISIONS = (1, 2, 4, 8, 16, 32)
MODES = ("localstage", "flat", "shaped")
FACES = range(26, 45)


def budgets(source, folder, n):
    rows = iter(records(source / "balance.csv"))
    rays = iter(records(source / "angular.csv"))
    for i in range(1, n + 1):
        for point in ("tr", "bdf"):
            path = folder / (f"tr-only-{i}.h5" if point == "tr" else f"trial-{1042+i}.h5")
            _, _, state = read(path, precise=True)
            stage = {}
            for j in FACES:
                r = next(rows)
                check((int(r["parts"]), int(r["i"]), r["point"], int(r["j"]), int(r["face"])) ==
                      (n, i, point, j, j-1), "Wrong moment row")
                check(float(r["flux"]) == state["F_1"][j-1], "Checkpoint flux changed")
                weight = float(r["weight"])
                check(0 <= weight <= 1, "Invalid moment weight")
                check((1-weight)*float(r["moment_flux"])+weight*float(r["tie"]) ==
                      float(r["reassembled"]), "Reassembled row mismatch")
                stage[j] = r
            for p, mode in product(SUBDIVISIONS, MODES):
                for j in FACES:
                    s = next(rays)
                    check((int(s["parts"]), int(s["i"]), s["point"], int(s["j"]),
                           int(s["p"]), s["mode"]) == (n, i, point, j, p, mode), "Wrong ray order")
                    check(float(s["radius"]) == state["r"][j-1], "Wrong shell radius")
                    scale = float(s["gross"])
                    check(scale > 0 and math.isfinite(scale), "Invalid total intensity scale")
                    # Same power converted to flux with the division in a different order.
                    check(abs(float(stage[j]["lab"])-float(s["solver"])) <= 3*math.ulp(scale),
                          "Different angular target")
                    if mode != "localstage":
                        check((float(s["low"]) < 0) == (int(s["negative"]) > 0), "Wrong sign count")
                        if p == 1:
                            check(int(s["negative"]) == 0, "Native angular replay lost positivity")
                    yield stage[j], s
    check(next(rows, None) is None and next(rays, None) is None, "Extra sweep records")


def report(window, data, out, parts=PARTS):
    root = window / "cloud"
    initial = window / "precision/initial.h5"
    verify_same_start(checkpoint(root, 1042), initial, compensated_exchange=True)
    folders = {n:data / "grids" / str(n) for n in parts}
    grid_report(root, (1041,1044,1042), initial, folders, out)
    tables, status, gaps = [], [], []
    previous = {}
    for n, folder in folders.items():
        if n <= 4:
            for name in ("sequence.csv", "radiation.csv"):
                check((folder / name).read_bytes() == (window / "precision" / str(n) / name).read_bytes(),
                      "Control history changed")
        angles = data / "angles" / str(n)
        endpoints = {}
        values = {}
        for r, s in budgets(angles, folder, n):
            p, mode, i, j = int(s["p"]), s["mode"], int(s["i"]), int(s["j"])
            key = mode, p
            if key not in values:
                values[key] = dict(n=n, mode=mode, p=p, negative=0, minimum=math.inf,
                                   peak_error=0., peak_history=0., peak_volume=0.)
            v = values[key]
            if j == 26 and mode != "localstage":
                v["negative"] += int(s["negative"])
                v["minimum"] = min(v["minimum"], float(s["low"]))
            v["peak_error"] = max(v["peak_error"], abs(float(s["flux"])-float(s["solver"]))/float(s["gross"]))
            v["peak_history"] = max(v["peak_history"], float(s["discrepancy"]))
            v["peak_volume"] = max(v["peak_volume"], float(s["error"]))
            if r["point"] == "bdf":
                if p == 1 and mode == "localstage":
                    endpoints[i,j] = {k:float(r[k]) for k in ("flux","lab","tie","transported","weight")}
                if i == n:
                    tables.append(dict(n=n, j=j, p=p, mode=mode, radius=s["radius"], weight=r["weight"],
                                       native=s["solver"], refined=s["flux"],
                                       delta=float(s["flux"])-float(s["solver"])))
        for v in values.values():
            if v["mode"] == "localstage":
                v["negative"] = v["minimum"] = None
            if v["p"] > 1:
                v["peak_history"] = None
            status.append(v)
        for (i,j), coarse in previous.items():
            fine = endpoints[2*i,j]
            diff = {k:fine[k]-coarse[k] for k in fine}
            gaps.append(dict(coarse=n//2, fine=n, index=i, j=j, delta_flux=diff["flux"],
                             delta_angle=diff["lab"], delta_tie=diff["tie"],
                             delta_motion=diff["flux"]-diff["transported"], delta_weight=diff["weight"]))
        previous = endpoints
    save(out / "angles.csv", tables)
    save(out / "checks.csv", status)
    save(out / "split.csv", gaps)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the checkpoint assertions")
    report(*map(Path, sys.argv[1:]))
