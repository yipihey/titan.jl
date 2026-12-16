"""Audit fixed-gas duration probes and matched-clock cloud refinements."""
import csv
import gzip
import math
from pathlib import Path
import sys

from check_lw_moments import C, EPS, close, write_rows
from check_stream_lw_blocks import check, rows
from check_stream_lw_stage import native
from compare_cloud_states import shell_volume


def dot(a, b):
    return math.fsum(x*y for x, y in zip(a, b, strict=True))


def probe(root, moments, mode):
    baseline = [r for r in rows(moments/"baseline"/"endpoints.csv") if r["step"] == "93"]
    source = [r for r in rows(moments/"moment"/"final.csv")
              if r["step"] == "93" and r["solve"] == "2"]
    assert len(baseline) == len(source) == 100
    seed = float(baseline[0]["start"])
    line = rows(root/"duration.csv")
    powers = [int(r["p"]) for r in line]
    assert powers == sorted(set(powers)) and powers[:3] == [0, 1, 2]
    result = []
    for rec in line:
        p = int(rec["p"])
        assert rec["mode"] == mode and rec["step"] == "93" and rec["solve"] == "2"
        dt = float(rec["dt"])
        assert dt == math.ldexp(float(baseline[0]["dt"]), -p)
        assert seed == float(rec["start"])
        directory = root / str(p)
        _, last, solved = check(directory, None, 1e-6, "Val{:response}()")
        key = ("93", "2", "recorded")
        info = last[key]
        assert info["status"] == rec["status"] and info["iter"] == rec["iter"]
        cells = rows(directory/"shells.csv")
        initial = cells[:100]
        final = cells[-100:]
        assert key in solved or rec["status"] != "resolved"
        adj = rows(directory/"adjoint.csv")
        assert [int(d["i"]) for d in adj] == list(range(1, 202))
        ends = []
        for j, (r, first, end) in enumerate(zip(baseline, initial, final, strict=True)):
            old, v = float(r["start"]), float(r["volume"])
            shift = old if j < 99 else 0
            assert float(first["E"]) == float(r["recorded"]) + shift
            energy = float(end["E"]) - shift
            ends.append(energy)
            if p == 0:
                expected = r if mode == "original" else source[j]
                assert math.isclose(energy, float(expected["E"]), rel_tol=1e-6)
            close(float(adj[j]["storage"]), (energy-old)*v/dt, (abs(energy)+old)*v/dt)
            for a, name, suffix in [(adj[j], "energy", "E"), (adj[j+101], "flux", "F")]:
                assert a["scale"] == end["scale_" + suffix]
                close(float(a["rhs"]), -float(end[name])/float(a["scale"]))
        assert ends[0] == float(rec["central"])
        assert sum(x <= 0 for x in ends) == int(rec["nonpositive"])
        close(2*float(rec["mean"]), ends[0]+seed, seed)
        z = [float(a["z"]) for a in adj]
        gain = math.fsum(map(abs, z))
        close(gain, float(rec["gain"]))
        assert int(rec["peak"]) == 1 + max(range(len(z)), key=lambda i: abs(z[i]))
        for name, v in [("correction", [float(a["rhs"]) for a in adj]),
                        ("derivative", [float(a["storage"])/float(a["scale"]) for a in adj])]:
            close(dot(z, v), float(rec[name]), dot(map(abs, z), map(abs, v)))
        if rec["status"] == "resolved":
            assert abs(float(rec["correction"])) <= 1e-6 * abs(2*float(rec["mean"])/ends[0])
        result.append(dict(mode=mode, power=p, dt=dt, status=rec["status"],
                           central=ends[0], nonpositive=rec["nonpositive"],
                           response_per_log_dt=rec["derivative"], gain=gain,
                           energy_gain=math.fsum(map(abs, z[:100])),
                           flux_gain=math.fsum(map(abs, z[100:])), peak=rec["peak"]))
    return result


def project_checks(directory, moments):
    # Use one fixed-material adjoint from solve 2 to predict the observed
    # Newton increments *after* the full gas solve in solve 1. Include
    # the outer boundary row. The origin has zero adjoint coefficient.
    trial = moments/"coupled93"
    matched = directory/"matched"
    zero = rows(matched/"duration.csv")[0]
    assert zero["p"] == "0" and zero["status"] == "resolved"
    adj = rows(matched/"0"/"adjoint.csv")
    weights = [-float(a["z"])*float(zero["central"])/float(a["scale"]) for a in adj]
    assert weights[100] == 0
    data = []
    for i, check_row in enumerate(rows(trial/"verification.csv"), 1):
        path = trial if i == 1 else trial/f"repeat-1-{i}"
        assert check_row["solve"] == "1" and check_row["status"] == "budget"
        cells = rows(path/"check-1"/"shells.csv")
        residual = [float(c["energy"]) for c in cells] + [0.] + [float(c["flux"]) for c in cells]
        terms = [w*r for w, r in zip(weights, residual, strict=True)]
        actual = float(cells[0]["trial_E"]) - float(cells[0]["E"])
        predicted = math.fsum(terms)
        data.append(dict(recheck=i, actual=actual, predicted=predicted,
                         energy=math.fsum(terms[:100]), flux=math.fsum(terms[100:]),
                         face2=terms[101], face3=terms[102],
                         peak=1+max(range(len(terms)), key=lambda k: abs(terms[k])),
                         relative=abs(predicted/actual - 1)))
    assert len(data) == 11
    return data


def central_coverage(path, expected):
    """Require a measured pair depth for each gap in the thin-face table."""
    depths = {}
    samples = rows(path)
    assert len(samples)==expected
    for k,r in enumerate(samples,1):
        assert int(r["step"])==k and int(r["face"])==2
        tau,weight,lo,hi = (float(r[name]) for name in ("tau","weight","lo","hi"))
        assert 0<=tau<math.inf and (lo,hi)==(0.1,1.)
        t = min(1.,max(0.,(tau-lo)/(hi-lo)))
        assert weight==1-t*t*t*(10+t*(-15+6*t))
        if weight==1:
            depths[k]=tau
    return depths


def history(path, clouds, *, expected=130, coverage=None):
    """Compare the first live face to the exact sign of its local thin tie."""
    anchors = {int(c["step"]): c for c in clouds if c["mode"] in ("seed", "original")}
    thin = (central_coverage(coverage,expected) if coverage is not None else
            dict.fromkeys(range(1,expected+1)))
    assert anchors.keys()<=thin.keys()
    data = {}
    with gzip.open(path, "rt") as f:
        for row in csv.DictReader(f):
            if row["face"] != "2":
                continue
            k = int(row["step"])
            assert k in thin and k not in data and float(row["bath"])==0
            if coverage is not None:
                assert float(row["tau"])==thin[k]
            area, flux, h = (float(row[name]) for name in ("area", "flux", "h"))
            target = C * (h * float(row["left" if h >= 0 else "right"]))
            close(target, float(row["target"]))
            gap = float(row["gap"])
            close(gap, flux-target, max(abs(flux), abs(target)))
            if k in anchors:
                close(area*gap, float(anchors[k]["defect_erg_s"]))
                assert float(row["left"]) == anchors[k]["central"]
            data[k] = dict(step=k, flux_erg_s=area*flux, target_erg_s=area*target,
                           defect_erg_s=area*gap, relative=row["relative"],
                           opposite=flux*target < 0, exceeds_flux=abs(gap)>abs(flux))
    assert list(data)==list(thin)
    # Keep one row per clock. No direction or mismatch is defined
    # once the thin equation requires a momentum contribution.
    return [data.get(k,dict(step=k,flux_erg_s=None,target_erg_s=None,defect_erg_s=None,
                            relative=None,opposite=None,exceeds_flux=None))
            for k in range(1,expected+1)]


def trajectories(directory, series):
    checks = directory / "check"
    profile = rows(checks / "thin.csv")
    results = []
    config, target, _ = native(series, 93)
    for mode, path in [("seed", series), ("original", series), ("half", directory/"base2"/"93"),
                       ("quarter", directory/"base4"/"93")]:
        selected = [r for r in profile if r["mode"] == mode]
        steps = sorted({int(r["step"]) for r in selected})
        assert steps[0] == (92 if mode == "seed" else 93)
        for step in steps:
            cfg, clock, st = native(path, step)
            assert cfg == config
            cells = [r for r in selected if int(r["step"]) == step]
            assert cells[0]["k"] == "1"
            for row in cells:
                k = int(row["k"])
                assert clock == (float(row["time"]), float(row["time_lo"]))
                for name, key, index in [("r","r",k), ("T","T",k-1), ("rho","rho",k-1),
                                         ("xH2","x_chem_2",k-1), ("left","E_3",k-1),
                                         ("right","E_3",k), ("flux","F_3",k)]:
                    assert float(row[name]) == st[key][index]
                h = float(row["h"])
                speed = st["F_3"][k] / C
                tie = h * st["E_3"][k-1 if h >= 0 else k]
                gap = speed - tie
                close(float(row["target"]), C*tie)
                close(float(row["power"]), 4*math.pi*st["r"][k]**2*C*gap)
                close(float(row["relative"]), abs(gap)/max(*st["E_3"][k-1:k+1], abs(speed)))
                close(float(row["volume"]), shell_volume(*st["r"][k-1:k+1]))
            centre = cells[0]
            results.append(dict(mode=mode, step=step, dt=centre["dt"], central=st["E_3"][0],
                                T=centre["T"], rho=centre["rho"], xH2=centre["xH2"],
                                thin=len(cells), gap=max(float(c["relative"]) for c in cells),
                                central_gap=centre["relative"], defect_erg_s=centre["power"],
                                exchange_erg_s=float(centre["material"])*float(centre["volume"])))
        if mode != "seed":
            assert clock == target
    return results


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 5:
        raise SystemExit("Enable assertions and supply DIRECTORY MOMENTS SERIES OUT")
    directory, moments, series, output = map(Path, sys.argv[1:])
    summary = [r for mode in ("original", "matched") for r in probe(directory/mode, moments, mode)]
    clouds = trajectories(directory, series)
    prediction = project_checks(directory, moments)
    series_flux = history(moments.parents[1]/"faces.csv.gz", clouds)
    output.mkdir()
    write_rows(output/"sensitivity.csv", summary)
    write_rows(output/"central.csv", clouds)
    write_rows(output/"predicted.csv", prediction)
    write_rows(output/"history.csv", series_flux)
