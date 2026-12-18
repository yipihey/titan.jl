"""Verify coupled ray-path experiments from their two-word histories."""
from decimal import Decimal, localcontext
from math import fsum
from pathlib import Path
import subprocess
import sys

from check_precision_defect import A_RAD, checkpoint, peaks, read, records, report, save
from cloud_ray_balance import balance, history, weights
from compare_cloud_states import checkpoint_config, compare


def ray_layout(n, first, last, bins):
    """Expand an independent ray-major layout by equal lengths."""
    i = 0
    for ray in range(1, n+1):
        for shell in range(ray, n+1):
            count = bins if first <= shell <= last else 1
            yield range(i, i+count)
            i += count


def inspect(path, grid, spans, bath, baseline=None):
    n = len(grid)
    _, _, state = read(path, precise=True)
    fine = history(path, n, segments=spans[-1].stop)
    # Each ray has equal length pieces within the parent half chord.
    # Divide its angular weight across them before integration.
    expanded = [[(j, w/len(spans[i])) for i, w in shell for j in spans[i]]
                for shell in grid]
    check = balance(bath, expanded, fine, state["E_1"], state["ir_lo"], zone=32)
    if baseline is not None:
        peak = Decimal(0)
        max_width = Decimal(0)
        for i, interval in enumerate(spans):
            for d in (0, 1):
                values = [fine[d][j]+fine[d+2][j] for j in interval]
                original = baseline[d][i]+baseline[d+2][i]
                gap = abs(sum(values)/len(interval)-original)
                peak = max(peak, gap/max(abs(original), bath))
                max_width = max(max_width, max(values)-min(values))
                # Both words of each mean are rounded once in the
                # analytical subdivision. Count one such error per piece.
                assert gap <= len(interval)*Decimal(sys.float_info.epsilon)**2*max(abs(original), bath)
        return dict(max_mean_error=float(peak), max_range=float(max_width), **check)
    return dict(max_mean_error=None, max_range=None, **check)


def equal(a, b, *keys):
    subprocess.run(["h5diff", "-q", a, b, *keys], check=True)


def buffer_costs(trials):
    # Both processes start cold on the quarter-step schedule. Compare
    # solver outputs before excluding compilation from the timing sample.
    parent = trials/"shape"
    for name in ("fresh", "reuse"):
        folder = trials/name
        equal(parent/"initial.h5", folder/"initial.h5")
        for f in ("layout.csv", "4/sequence.csv", "4/radiation.csv", "4/stage.csv"):
            assert (parent/f).read_bytes() == (folder/f).read_bytes(), (name, f)
        costs = list(records(folder/"4/cost.csv"))
        assert [int(c["step"]) for c in costs] == list(range(1397, 1401))
        for step in range(1397, 1401):
            f = f"4/trial-{step}.h5"
            equal(parent/f, folder/f)
        warm = costs[1:]
        yield dict(name=name, warm_steps=len(warm),
                   allocated=sum(int(c["bytes"]) for c in warm),
                   wall_s=fsum(float(c["wall_s"]) for c in warm),
                   compile_s=fsum(float(c["compile_s"]) for c in warm),
                   peak_rss_bytes=max(int(c["peak_rss_bytes"]) for c in costs))


def audit(root, original, trials, output):
    source = checkpoint(root, 1396)
    cfg, _, state = read(source, precise=True)
    grid = weights(state["r"])
    assert len(grid) == 101
    baseline = history(source, len(grid))
    output.mkdir()
    angular, fields, metrics, work = [], [], [], []
    reference = (1, 2, 4)
    paths, flux = report(root, original, output/"parent", 1396, reference, span=1)
    for name, bins, shape, parts in (("control", 1, "profile", (1,)),
                                     ("shape", 8, "profile", reference),
                                     ("flat", 8, "flat", reference)):
        folder = trials/name
        layout, = records(folder/"layout.csv")
        assert (int(layout["bins"]), layout["shape"], int(layout["first"]), int(layout["last"])) == (bins, shape, 30, 34)
        spans = list(ray_layout(len(grid), 30, 34, bins))
        assert len(spans) == 5151 and spans[-1].stop == int(layout["segments"])
        bath = Decimal(float(layout["bath"]))
        rad = checkpoint_config(cfg)["radiation"]
        # The upper edge lies above 160 kT, so the omitted Planck
        # tail is below a binary64 spacing of the total bath.
        assert rad["t_cmb"] == 54.5 and rad["edges_ev"][0] == 0.7551
        assert bath == Decimal(A_RAD*rad["t_cmb"]**4)
        start = folder/"initial.h5"
        assert not any(s["changed"] for s in compare(source, start))
        for key in ("/meta", "/controller"):
            equal(source, start, key, key)
        init = inspect(start, grid, spans, bath, baseline)
        assert (init["max_range"] == 0) == (shape == "flat" or bins == 1)
        angular.append(dict(name=name, parts=0, seq=0, **init))
        other, series = report(root, folder, output/name, 1396, parts, span=1, compare_profiles=compare)
        if name == "shape":
            profile_paths, profile_flux = other, series
        for p in parts:
            if name == "control":
                equal(source, start)
                equal(paths[str(p)], other[str(p)])
            steps = list(records(folder/str(p)/"sequence.csv"))
            assert [int(s["goal"]) for s in steps] == list(range(1, p+1))
            for i, s in enumerate(steps, 1):
                path = folder/str(p)/f"trial-{1396+i}.h5"
                angular.append(dict(name=name, parts=p, seq=i, **inspect(path, grid, spans, bath)))
            fields.extend(dict(name=name, parts=p, **r)
                          for r in compare(paths[str(p)], other[str(p)]))
            metrics.extend(dict(parts=p, **r) for r in peaks(
                cfg, state, {"parent":flux[p], name:series[p]}, ("parent", name), interior=False))
            if name == "flat":
                fields.extend(dict(name="flat_minus_shape", parts=p, **r)
                              for r in compare(profile_paths[str(p)], other[str(p)]))
                metrics.extend(dict(parts=p, **r) for r in peaks(
                    cfg, state, {"shape":profile_flux[p], name:series[p]}, ("shape", name), interior=False))
            for label, data, result in (("parent", original, flux), (name, folder, series)):
                if label == "parent" and name != "shape":
                    continue
                rows = list(records(data/str(p)/"sequence.csv"))
                cost = list(records(data/str(p)/"cost.csv"))
                work.append(dict(name=label, parts=p, mean33=result[p][0][32], last33=result[p][1][32],
                                 newton=sum(int(r["accepted_newton"]) for r in rows),
                                 gmres=sum(int(r["gmres"]) for r in rows),
                                 net_s=fsum(float(r["wall_s"])-float(r["compile_s"]) for r in cost),
                                 allocated=sum(int(r["bytes"]) for r in cost)))
    save(output/"angular.csv", angular)
    save(output/"work.csv", work)
    save(output/"fields.csv", fields)
    save(output/"flux.csv", metrics)
    save(output/"buffers.csv", buffer_costs(trials))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    with localcontext() as ctx:
        # The angular volumes involve subtractions at cloud-to-core
        # radius ratios above 10^11, followed by two-word field sums.
        ctx.prec = 90
        audit(*map(Path, sys.argv[1:]))
