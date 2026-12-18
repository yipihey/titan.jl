"""Audit the accepted projection, restart pairing and direct transport limit."""
from decimal import Decimal, localcontext
from hashlib import sha256
from math import isfinite
from pathlib import Path
import re
import struct
import subprocess
import sys

from check_ir_reference import coupled
from check_precision_defect import checkpoint, read, records, save, peaks, profiles
from cloud_prefix import file_digest, pinned_provenance
from cloud_ray_balance import energy_pairs, history, weights


def extract(file):
    text = subprocess.check_output(["h5dump", "-y", "-m", "%.17g", file], text=True)
    fields = dict(re.findall(r'DATASET "(\w+)" \{.*?DATA \{(.*?)\}', text, re.S))
    arrays = {}
    for field, value in fields.items():
        if field == "checkpoint_sha256":
            arrays[field] = value.strip().strip('"')
        elif field == "history_sha256":
            arrays[field] = bytes(map(int, value.split(",")))
        else:
            arrays[field] = tuple(map(float, value.split(",")))
    return arrays


def inspect(file, state, grid, bath, step):
    data = extract(file)
    _, clock, s = read(state, precise=True)
    assert data["checkpoint_sha256"] == file_digest(state)
    assert data["version"] == (1,) and data["step"] == (step,) and data["clock"] == clock
    rays = history(state, len(grid))
    digest = sha256()
    for column in rays:
        digest.update(struct.pack(f"<{len(column)}d", *column))
    assert digest.digest() == data["history_sha256"]
    low, pairs = energy_pairs(bath, grid, rays, s["E_1"], s["ir_lo"])
    delta, means, ext = (data[k] for k in ("shift", "mean", "chi_cm_inv"))
    assert len(grid) == len(delta) == len(means) == len(ext)
    assert all(0 <= a < float("inf") for a in ext)
    assert all(isfinite(x) and x < y and 0 < y < float("inf") for x, y in zip(delta, means))
    # Independent integration of all two-word intensities. Compare the
    # recorded mean (rounded in the angular sum) and stored scalar energy.
    angular = max(abs(Decimal(m)-a)/a for m, (_, a) in zip(means, pairs))
    scalar = max(abs(s-a)/s for s, a in pairs)
    assert angular <= 2*len(grid)*sys.float_info.epsilon
    k = max(range(len(delta)), key=lambda k: abs(delta[k]/means[k]))
    return dict(step=step, shell=k+1, largest_fraction=delta[k]/means[k],
                fraction32=delta[31]/means[31], fraction34=delta[33]/means[33],
                angular=float(angular), scalar=float(scalar), minimum=float(low/bath))


def release(path, seed):
    initial = list(records(path/"start.csv"))
    assert [int(x["k"]) for x in initial] == list(range(1, 102))
    for i, row in enumerate(initial):
        assert float(row["mean"]) == seed["mean"][i]
        assert float(row["shift"]) == seed["shift"][i]
        assert float(row["accepted"]) == seed["chi_cm_inv"][i] == float(row["chi"])
        assert float(row["fraction"]) == float(row["shift"])/float(row["mean"])
    results = iter(records(path/"release.csv"))
    medium = list(records(path/"medium.csv"))
    length = float(medium[31]["r"])-float(medium[30]["r"])
    for cap in (0.1, 0.05, 0.025, 0.0125, 0):
        for duration in (1/16, 1, 16):
            r = {k: float(v) for k, v in next(results).items()}
            assert r["cap"] == cap and r["tau"] == duration and r["h"] == duration*length
            assert r["original"] == r["faces"]
            assert r["difference"] == r["tracked"]-r["original"]
            assert (r["difference"] == 0) == (cap == 0)
            overlap = min(1., r["ext32"]/seed["chi_cm_inv"][31])
            old = initial[31]
            assert r["offset"] == overlap*float(old["fraction"])*float(old["summed"])
            assert r["residue"] == r["offset"]/(1+r["h"]*r["ext32"])
            assert r["low"] > 0 and 0 <= r["defect"] < len(initial)*sys.float_info.epsilon
            yield dict(cap=cap, crossing_fraction=duration, **{k: r[k] for k in
                       ("original", "tracked", "faces", "difference", "residue", "defect")},
                       fractional=r["difference"]/r["original"])
    assert next(results, None) is None


def timing(path):
    tests = iter(records(path/"signals.csv"))
    medium = list(records(path/"medium.csv"))
    for k in (34, 30):
        gap = max(float(medium[k-2]["r"])-float(medium[31]["r"]),
                  float(medium[31]["r"])-float(medium[k-1]["r"]))
        for depth in (8, 32, 128, 512, 2048, 8192):
            for name in ("direct", "tracked", "faces"):
                for factor in (0.5, 2.):
                    row = next(tests)
                    assert (int(row["k"]), int(row["depth"]), row["name"],
                            float(row["factor"])) == (k, depth, name, factor)
                    assert gap == float(row["gap"]) == depth*float(row["h"])
                    assert float(row["low"]) >= 0 and 0 <= float(row["defect"]) < len(medium)*sys.float_info.epsilon
                    delta = float(row["alt"])-float(row["base"])
                    assert delta == float(row["delta"]) and isfinite(delta)
                    if name != "faces":
                        assert float(row["offset"]) == 0
                    yield dict(source=k, depth=depth, method=name, factor=factor,
                               delta=delta, relative=delta/float(row["base"]),
                               offset=float(row["offset"]), defect=float(row["defect"]))
    assert next(tests, None) is None


def audit(root, baseline, trials, output):
    source = trials/"source"
    pinned_provenance(source, source/"pin/prefix.sha256", range(1395, 1398))
    for k in (1396, 1397):
        assert file_digest(checkpoint(source, k)) == file_digest(checkpoint(root, k))
    seed = trials/"seed"
    subprocess.run(["h5diff", "-q", checkpoint(root, 1396), seed/"trial-1396.h5"], check=True)
    cfg, _, initial = read(checkpoint(root, 1396), precise=True)
    grid = weights(initial["r"])
    probes = trials/"probes"
    bath = Decimal(float(next(iter(records(probes/"medium.csv")))["bath"]))
    first = seed/"projection-1396.h5"
    rows = [dict(method="seed", parts=0, **inspect(first, checkpoint(root, 1396), grid, bath, 1396))]
    output.mkdir()
    save(output/"release.csv", release(probes, extract(first)))
    save(output/"signals.csv", timing(probes))
    flux, diffs = {}, []
    for method in ("tracked", "faces"):
        for n in (1, 2, 4):
            folder = trials/method/str(n)
            for step in range(1397, 1397+n):
                state = folder/f"trial-{step}.h5"
                record = folder/f"projection-{step}.h5"
                rows.append(dict(method=method, parts=n, **inspect(record, state, grid, bath, step)))
            if n == 2:
                other = trials/method/"restart"
                inspect(other/record.name, other/state.name, grid, bath, step)
                a, b = extract(record), extract(other/record.name)
                # HDF5 containers can have different timestamps.
                del a["checkpoint_sha256"], b["checkpoint_sha256"]
                assert a == b
            if method == "faces":
                diffs.extend(dict(parts=n, **x) for x in profiles(trials/"tracked"/str(n)/state.name, state))
    save(output/"history.csv", rows)
    save(output/"face_changes.csv", diffs)
    coupled(root, baseline, trials, output, methods=("tracked", "faces"))
    for method in ("tracked", "faces"):
        f = list(records(output/method/"flux.csv"))
        flux[method] = [[float(row[key+"_4"]) for row in f] for key in ("mean", "last")]
    save(output/"face_flux.csv", peaks(cfg, initial, flux, ("tracked", "faces"), interior=False))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    with localcontext() as context:
        context.prec = 90
        audit(*map(Path, sys.argv[1:]))
