"""Relate the actual Newton exit weights to unscaled Run 66 LW equations."""
from collections import defaultdict
import csv
import re
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from check_lw_rows import C, C2, GAMMA, check_stage, frozen_transport, read, save, summarize


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def native(series, step, *, synthetic=False, controller=None):
    prefix = "synthetic" if synthetic else "checkpoint"
    path = series/f"{prefix}-{step}"/"stream.h5"
    assert sha256(path.read_bytes()).hexdigest() == (path.parent/"sha256").read_text().strip()
    with tempfile.TemporaryDirectory() as tmp:
        name = Path(tmp)/"native.h5"
        subprocess.run(["h5dump", "-b", "NATIVE", "-d", "/native", "-o", name, path],
                       check=True, stdout=subprocess.DEVNULL)
        if controller is not None:
            data = subprocess.check_output(
                ["h5dump", "-y", "-m", "%.17g", "-g", "/meta", "-g", "/controller", name],
                text=True)
            keys = re.findall(r'^ *ATTRIBUTE "([^"]+)"', data, re.M)
            values = re.findall(r"DATA \{\n(.*?)\n\s*\}", data, re.S)
            assert not controller and len(set(keys)) == len(keys)
            controller.update(zip(keys, map(float, values), strict=True))
            assert controller["step"] == step
        return read(name, precise=True)


def weight_norm(r):
    scale = float(r["scale"])
    x = float(r["weight"])*abs(float(r["row"])/(scale if scale > 0 else 1.))
    assert 0 <= x <= float(r["norm"]) <= float(r["cap"])
    return x


def audit(series, trace, out):
    steps = {int(r["step"]): r for r in rows(series/"steps.csv")}
    verified = rows(trace/"verified.csv")
    totals, faces = [], []
    assert verified and len({r["step"] for r in verified}) == len(verified)
    for record in verified:
        k = int(record["step"])
        directory = trace/str(k)
        step = steps[k]
        assert record["checkpoint"] == (series/f"checkpoint-{k}"/"sha256").read_text().strip()
        conf, _, before = native(series, k-1)
        cfg, clock, after = native(series, k)
        assert cfg == conf and clock == (float(step["time"]), float(step["time_lo"]))
        n = len(after["E_3"])
        raw = defaultdict(list)
        for r in rows(directory/"lw.csv"):
            assert int(r["step"]) == k
            raw[int(r["solve"])].append(r)
        weights = defaultdict(list)
        for r in rows(directory/"weights.csv"):
            assert int(r["step"]) == k
            weight_norm(r)
            weights[int(r["solve"])].append(r)
        stages = rows(directory/"angular.csv")
        mid = None
        for angular, theta, factor in zip(stages[-2:], (.5, 1.), (GAMMA, C2), strict=True):
            solve = int(angular["solve"])
            assert angular["converged"] == "true" and float(angular["theta"]) == theta
            stage = check_stage(raw[solve], before, after, mid, float(step["dt"])*factor, theta)
            frozen_transport(stage)
            item = summarize(k, theta, stage)
            w = weights[solve]
            assert len(w) == 2*n+1
            E, F = w[:n], w[n:]
            assert {int(r["eq"]) for r in E} == {10}
            assert {int(r["eq"]) for r in F} == {11}
            assert float(F[0]["row"]) == 0. and int(F[0]["k"]) == 1
            for i, r in enumerate(stage):
                assert int(E[i]["k"]) == i+1 and int(F[i+1]["k"]) == i+2
                assert float(E[i]["row"]) == r["energy"]
                assert float(F[i+1]["row"]) == r["momentum"]
                if r["tie"] != 1:
                    continue
                a = F[i+1]
                bound = max(r["stage_E"], stage[i+1]["stage_E"])
                ratio = abs(r["stage_F"])/(C*bound)
                gap = abs(r["defect"])/max(bound, abs(r["stage_F"])/C)
                faces.append(dict(step=k, solve=solve, theta=theta, face=i+2, ratio=ratio,
                                  gap=gap, weight=a["weight"], scale=a["scale"],
                                  row=a["row"], scaled=weight_norm(a), cap=a["cap"]))
            item.update(max_energy=max(map(weight_norm, E)), max_flux=max(map(weight_norm, F)),
                        cap=w[0]["cap"], norm=w[0]["norm"])
            assert all(float(r["norm"]) == float(item["norm"]) and
                       float(r["cap"]) == float(item["cap"]) for r in w)
            totals.append(item)
            mid = stage
    out.mkdir()
    save(out/"stages.csv", totals)
    save(out/"faces.csv", faces)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 4:
        raise SystemExit("Enable assertions and supply SERIES TRACE OUT")
    audit(*map(Path, sys.argv[1:]))
