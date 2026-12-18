"""Audit the two projected transport trials and prescribed source probes."""
from math import fsum, isfinite
from pathlib import Path
import sys
from check_precision_defect import C, checkpoint, read, records, report, save, profiles, peaks


def prescribed(folder, reference, output):
    medium = list(records(folder/"medium.csv"))
    assert medium == list(records(reference/"medium.csv"))
    # The original stationary test records the same frozen field with
    # a different order of operations in the final conversion to flux.
    bound = len(medium)*sys.float_info.epsilon
    assert len(medium) == 101 and float(medium[31]["tie"]) < 1
    assert float(medium[32]["tie"]) < 1 and float(medium[33]["tie"]) == 1
    original = {int(s["parts"]): s for s in records(reference/"response.csv")
                if s["mode"] == "split" and s["init"] == "steady"}
    steady = iter(records(folder/"steady.csv"))
    signals = iter(records(folder/"distant.csv"))
    labels = ("original", "reference_input", "adjacent_input", "prior_input")
    comparisons, changes = [], []
    all_scales = (1, 2, 4, 8, 16, 32, 64, 128)
    for name in labels:
        for p in all_scales:
            row = next(steady)
            assert row["label"] == name and int(row["p"]) == p
            base = float(row["reference"])
            assert abs(base-float(original[p]["steady"])) < bound*base
            assert float(row["dt"]) == float(original[p]["dt"])
            tr, last = (float(row[k])-base for k in ("tr", "last"))
            defect = float(row["defect"])
            assert float(row["low"]) > 0 and 0 <= defect < bound
            if name == "original":
                assert abs(tr-float(original[p]["tr_delta"])) < bound*base
                assert abs(last-float(original[p]["last_delta"])) < bound*base
            else:
                assert max(abs(tr), abs(last)) < bound*base
            comparisons.append(dict(method=name, parts=p, reference=base, tr_delta=tr,
                                    last_delta=last, defect=defect, removed=float(row["removed"])))
            for k in (40, 34, 30):
                q = next(signals)
                assert (q["label"], int(q["p"]), int(q["source"])) == (name, p, k)
                gap = max(float(medium[k-2]["r"])-float(medium[31]["r"]),
                          float(medium[31]["r"])-float(medium[k-1]["r"]))
                assert gap == float(q["gap"]) == p*float(q["h"]) > 0
                start, delta = float(q["base"]), float(q["difference"])
                assert isfinite(delta) and float(q["perturbed"])-start == delta
                changes.append(dict(method=name, source=k, depth=p, delta=delta,
                                    relative=delta/start, offset=float(q["offset"])))
    assert next(steady, None) is None and next(signals, None) is None
    vacuum = iter(records(folder/"vacuum.csv"))
    for p in (1, 16, 128):
        for name in labels[1:]:
            row = next(vacuum)
            assert (row["label"], int(row["p"])) == (name, p)
            assert float(row["low"]) >= 0 and 0 <= float(row["defect"]) < bound
            assert float(row["h"])*p == 2*float(medium[31]["r"])
    assert next(vacuum, None) is None
    save(output/"steady.csv", comparisons)
    save(output/"signals.csv", changes)
    pulses(folder, medium, output)


def pulses(folder, medium, output):
    def pair(rows, source, n, depth, **indices):
        a, b = next(rows), next(rows)
        gap = max(float(medium[source-2]["r"])-float(medium[31]["r"]),
                  float(medium[31]["r"])-float(medium[source-1]["r"]))
        assert (a["changed"], b["changed"]) == ("false", "true")
        for s in (a, b):
            assert (int(s["source"]), int(s["p"])) == (source, n)
            assert float(s["duration"]) == gap/(depth*C)
            assert float(s["low"]) >= 0 and isfinite(float(s["flux"]))
            assert all(str(v) == s[k] for k, v in indices.items())
        base = float(a["flux"])
        delta = float(b["flux"])-base
        return dict(source=source, parts=n, **indices, seconds=float(a["duration"]),
                    control=base, change=delta, relative=delta/base), a, b

    front = iter(records(folder/"front.csv"))
    spatial = iter(records(folder/"spatial.csv"))
    time, space = [], []
    for source in (34, 30):
        for n, scale in ([(i, 8) for i in (1, 2, 4, 8, 16, 32)] +
                         [(2, d) for d in (32, 128, 512, 2048)]):
            for kind in ("original", "inferred", "tracked"):
                r, a, b = pair(front, source, n, scale, kind=kind)
                assert int(a["depth"]) == int(b["depth"]) == scale
                residual = max(float(s["defect"]) for s in (a, b))
                assert isfinite(residual) and residual >= 0
                time.append(dict(**r, crossing_fraction=1/scale, defect=residual))
        for mode in ("both", "chord", "angle"):
            for bins in (1, 2, 4, 8, 16):
                for n in (8, 32):
                    r, a, b = pair(spatial, source, n, 8, mode=mode, bins=bins)
                    assert int(a["segments"]) == int(b["segments"]) >= 5151
                    space.append(dict(**r, segments=int(a["segments"])))
        for n in (8, 32):
            identical = {(s["control"], s["change"], s["segments"]) for s in space
                         if s["source"] == source and s["parts"] == n and s["bins"] == 1}
            assert len(identical) == 1
    assert next(front, None) is None and next(spatial, None) is None
    save(output/"front.csv", time)
    save(output/"spatial.csv", space)


def coupled(root, baseline, trials, output, methods=("reference", "adjacent", "prior")):
    cfg, _, initial = read(checkpoint(root, 1396), precise=True)
    parts = (1, 2, 4)
    paths, flux = report(root, baseline, output/"control", 1396, parts, span=1)
    rows, fields, differences = [], [], []
    for method in methods:
        folder = trials/method
        other, series = report(root, folder, output/method, 1396, parts, span=1)
        for p in parts:
            for label, data in (("control", baseline), (method, folder)):
                lines = list(records(data/str(p)/"sequence.csv"))
                assert [int(s["goal"]) for s in lines] == list(range(1, p+1))
                if label == "control" and method != methods[0]:
                    continue
                m, end = flux[p] if label == "control" else series[p]
                cost = list(records(data/str(p)/"cost.csv"))
                net = fsum(float(s["wall_s"])-float(s["compile_s"]) for s in cost)
                rows.append(dict(method=label, parts=p, mean33=m[32], end33=end[32],
                                 newton=sum(int(s["accepted_newton"]) for s in lines),
                                 gmres=sum(int(s["gmres"]) for s in lines), net_s=net))
            fields.extend(dict(method=method, parts=p, **r)
                          for r in profiles(paths[str(p)], other[str(p)]))
            differences.extend(dict(parts=p, **r) for r in peaks(
                cfg, initial, {"control":flux[p], method:series[p]}, ("control", method), interior=False))
    save(output/"work.csv", rows)
    save(output/"differences.csv", fields)
    save(output/"flux.csv", differences)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    root, baseline, reference, trials, output = map(Path, sys.argv[1:])
    output.mkdir()
    prescribed(trials/"probes", reference, output)
    coupled(root, baseline, trials, output)
