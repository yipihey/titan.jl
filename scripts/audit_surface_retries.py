"""Compare the two 5040 replays against each other and the published history."""
import argparse
import csv
from pathlib import Path
from math import fsum


def records(path):
    stages = []
    sources = []
    for line in path.read_text().splitlines():
        if line.startswith("Source "):
            sources.append(line)
            continue
        if not line.startswith(("Stage (", "Step (")):
            continue
        kind, body = line.split(" (", 1)
        if not body.endswith(")"):
            raise ValueError("Truncated record")
        row = dict(pair.split(" = ") for pair in body[:-1].split(", "))
        if kind == "Stage":
            stages.append(row)
        else:
            if not stages or stages[-1]["converged"] != "true":
                raise ValueError("Missing converged stage")
            yield row, stages
            stages = []
    if stages:
        raise ValueError("Incomplete step")
    if sources != [
        "Source 0 2cecfef42c97cb93950fa2c300305ae6dcb4ab62c87b45791e232b7af3242aeb",
        "Source 5040 064ffe3a8535529a9a2666d98cb8ba59a1658f2c67371de35f451f6dabf13645",
    ]:
        raise ValueError("Unexpected checkpoint provenance")


def paired(control, trial):
    for i, (a, left), (b, right) in zip(
            range(5041,5047), records(control), records(trial), strict=True):
        if int(a["step"]) != i or a != b:
            raise ValueError(f"Different accepted diagnostics at step {i}")
        for old, new in zip(left, right, strict=True):
            for name in ("dt","θ","converged"):
                if old[name] != new[name]:
                    raise ValueError(f"Different stage sequence at step {i}")
            if old["converged"] == "true" and any(
                    old[k] != new[k] for k in old if k != "elapsed"):
                raise ValueError(f"Changed converged stage at step {i}")
        yield a, left, right


def compare(perf, control, trial):
    with perf.open() as stream:
        reference = [r for r in csv.DictReader(stream) if 5041 <= int(r["step"]) <= 5046]
    keys = dict(step="step", time="t_s", time_lo="time_lo_s", dt_used="dt_s",
                niters="newton_iters", err_est="err_est", rejN="rej_newton", rejE="rej_err")
    for ref, (a, left, right) in zip(reference, paired(control,trial), strict=True):
        i = int(a["step"])
        for name, column in keys.items():
            if float(a[name]) != float(ref[column]):
                raise ValueError(f"Different {name} at step {i}")
        for variant, stages in (("upstream",left), ("trial",right)):
            total = {k:sum(int(r[k]) for r in stages)
                     for k in ("niters","ncauchy","gmres","assemblies","reuses")}
            yield dict(step=i, variant=variant, dt_s=a["dt_used"], rejected=a["rejN"],
                       stages=len(stages), **total,
                       stage_s=fsum(float(r["elapsed"]) for r in stages))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("perf","control","trial","output"):
        parser.add_argument(key,type=Path)
    args = parser.parse_args()
    rows = list(compare(args.perf,args.control,args.trial))
    with args.output.open("x",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
