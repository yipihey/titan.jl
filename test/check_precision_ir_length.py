"""Compare substeps of the same 1396→1397 interval and frozen source controls."""
from math import expm1, fsum, isclose, isfinite, log2, sqrt
from pathlib import Path
import sys
from check_precision_defect import C, checkpoint, read, records, report, save


def coupled(root, trials, output):
    parts = (1, 2, 4, 8, 16)
    _, flux = report(root, trials, output, 1396, parts, span=1)
    _, _, initial = read(checkpoint(root, 1396), precise=True)
    j = 33
    rows, samples = [], {}
    for n in parts:
        folder = trials/str(n)
        steps = list(records(folder/"sequence.csv"))
        stages = [s for s in records(folder/"stage.csv") if int(s["face"]) == j]
        assert len(steps) == len(stages) == n
        previous = initial["F_1"][j-1]
        values = []
        for i, (s, stage) in enumerate(zip(steps, stages, strict=True), 1):
            assert int(s["goal"]) == i and stage["step"] == s["step"]
            tr, end = float(stage["tr"]), float(stage["endpoint"])
            midpoint = (previous+tr)/2
            mean = midpoint/sqrt(2)+(1-1/sqrt(2))*end
            rows.append(dict(parts=n, seq=i, face=j, dt=float(s["dt_s"]), error=float(s["err_est"]),
                             start=previous, midpoint=midpoint, endpoint=end, mean=mean))
            values.append((float(s["dt_s"]), mean))
            previous = end
        assert isclose(weighted(values), flux[n][0][j-1], rel_tol=1e-15)
        samples[n] = values
    save(output/"stages.csv", rows)
    # Compare integrals over identical half intervals. Do not discard
    # the large initial adjustment from the full-interval comparison.
    windows = []
    for n in parts[1:-1]:
        for half in (0, 1):
            def average(p):
                return weighted(samples[p][half*p//2:(half+1)*p//2])
            a, b = average(n), average(2*n)
            windows.append(dict(left=n, right=2*n, face=j, half=half+1, coarse=a, fine=b,
                                delta=b-a, normalized=(b-a)/max(map(abs, flux[2*n][0]))))
    save(output/"halves.csv", windows)


def weighted(values):
    # Exact target clocks can require ulp differences between durations.
    return fsum(dt*v for dt, v in values)/fsum(dt for dt, _ in values)


def frozen(folder, output):
    medium = list(records(folder/"medium.csv"))
    assert [int(s["k"]) for s in medium] == list(range(1, 102))
    parts = (1, 2, 4, 8, 16, 32, 64, 128)
    source = iter(records(folder/"response.csv"))
    rows = []
    for mode in ("direct", "gain", "split"):
        for init in ("steady", "checkpoint"):
            for n in parts:
                group = [next(source) for _ in medium]
                for i, s in enumerate(group):
                    assert (mode, init, n, i+1) == (s["mode"], s["init"], int(s["parts"]), int(s["k"]))
                    assert all(isfinite(float(v)) for k, v in s.items() if k not in ("mode", "init"))
                    assert float(s["energy"]) > 0 and float(s["gain"]) >= 0
                # Do not compare prescribed thick-face powers to ray predictions.
                free = [s for s, m in zip(group, medium, strict=True) if float(m["tie"]) == 1]
                peak = max(abs(float(s["steady"])) for s in free)
                def delta(s, field):
                    return float(s[field])-float(s["steady"])
                if mode == "direct":
                    mismatch = max(abs(float(s["steady"])-float(m["steady"]))
                                   for s, m in zip(group, medium, strict=True) if float(m["tie"]) == 1)
                    # Direct segment integration and the stationary limit
                    # use different sums. Allow one spacing per shell.
                    assert mismatch/peak < len(medium)*sys.float_info.epsilon
                s = group[31]
                worst = max(free, key=lambda r: abs(delta(r, "tr")))
                rows.append(dict(mode=mode, init=init, parts=n, dt=float(s["dt"]),
                                 face=33, steady=float(s["steady"]), tr_delta=delta(s, "tr"),
                                 last_delta=delta(s, "last"), free_max_face=int(worst["k"])+1,
                                 free_relative=abs(delta(worst, "tr"))/peak))
    assert next(source, None) is None
    save(output/"response.csv", rows)
    influence = list(records(folder/"influence.csv"))
    results = []
    for n in (1, 4, 16, 64):
        group = [s for s in influence if int(s["parts"]) == n]
        assert len(group) == len({int(s["k"]) for s in group}) > 0
        ref, = [r for r in rows if r["mode"] == "split" and r["init"] == "steady" and r["parts"] == n]
        for s in group:
            assert float(s["base"])-float(s["steady"]) == ref["tr_delta"]
            results.append(dict(parts=n, k=int(s["k"]), relative_shift=float(s["shift"])/float(s["energy"]),
                                delta=ref["tr_delta"], without=float(s["trial"])-float(s["steady"]),
                                change=float(s["trial"])-float(s["base"])))
    save(output/"influence.csv", results)
    reference, = [s for s in influence if s["parts"] == "1" and s["k"] == "32"]
    samples = iter(records(folder/"scalar.csv"))
    convergence = []
    for init in ("steady", "relax"):
        previous = None
        for n in parts[:6]:
            s = next(samples)
            assert (s["init"], int(s["parts"]), int(s["k"])) == (init, n, 32)
            duration = float(s["duration"])
            depth = C*float(medium[31]["chi"])*duration
            if init == "relax":
                assert isclose(depth, 1, rel_tol=1e-15)
            steady = float(s["steady"])
            assert steady == float(reference["shift"]) and float(s["flux"]) == float(reference["steady"])
            exact = steady if init == "steady" else -expm1(-depth)*steady
            error = abs(float(s["value"])-exact)/abs(steady)
            flux_error = float(s["fluxerr"])/abs(float(s["flux"]))
            defect = float(s["defect"])
            # Allow one spacing per shell for the angle sums and the
            # balance check. Test the small signed scalar on its own scale.
            bound = len(medium)*sys.float_info.epsilon
            assert 0 <= flux_error < bound and 0 <= defect < bound
            if init == "steady":
                assert error*abs(steady) < bound*float(reference["energy"])
            elif previous is not None:
                assert 0 < error < previous
            order = log2(previous/error) if init == "relax" and previous is not None else None
            convergence.append(dict(init=init, parts=n, duration=duration, exact=exact,
                                    value=float(s["value"]), error=error, order=order,
                                    flux_error=flux_error, defect=defect))
            previous = error
    assert next(samples, None) is None
    save(output/"scalar.csv", convergence)
    pulses = iter(records(folder/"release.csv"))
    release = []
    for bins in (1, 2, 4):
        for n in parts:
            s = next(pulses)
            assert (int(s["parts"]), int(s["bins"]), int(s["k"])) == (n, bins, 32*bins)
            assert float(s["amount"]) == float(reference["shift"])
            assert float(s["duration"]) == 2*float(medium[31]["r"])/C
            # In this counterexample chi and the forcing both vanish.
            # The independent scalar must therefore keep its initial value.
            assert isclose(float(s["separate"]), 1, rel_tol=bins*32*sys.float_info.epsilon)
            low = float(s["min_total"])
            rays = float(s["in_rays"])
            assert isfinite(low) and isfinite(rays)
            release.append(dict(bins=bins, parts=n, min_total=low, physical_stages=low >= 0,
                                exact=0, rays=rays, separate=float(s["separate"])))
    assert next(pulses, None) is None
    save(output/"release.csv", release)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    root, trials, medium, output = map(Path, sys.argv[1:])
    coupled(root, trials, output)
    frozen(medium, output)
