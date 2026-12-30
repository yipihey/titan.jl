"""Compare accepted-step logs between first crossings of surface mass in solar units."""
import csv
import sys
from pathlib import Path
from statistics import mean, median


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def history(path, last_step=None):
    other = (path / "steps_eulerian.csv").exists()
    if other:
        stream = rows(path / "steps_eulerian.csv")
        fields = "M_star_Msun niters rejN rejE"
    else:
        stream = rows(path / "solver.csv")
        fields = "M_surface newton rejected_newton rejected_error"
        diag = {int(float(r["step"])): r for r in rows(path / "diagnostics.csv")}
    mass, nit, rn, re = fields.split()
    track = []
    for r in stream:
        step = int(r["step"])
        if last_step is not None and step > last_step:
            break
        if track and step != track[-1]["step"] + 1:
            raise ValueError(f"noncontiguous history at {step}")
        d = r if other else diag[step]
        track.append(dict(step=step, mass=float(d[mass]), temp=float(d["T_c"]),
                          dt=float(r["dt_s"]), wall=float(r["wall_s"]),
                          nit=int(r[nit]), rejects=int(r[rn])+int(r[re])))
    return track


def interval(track, low, high):
    first = next(i for i, r in enumerate(track) if r["mass"] >= low)
    last = next(i for i, r in enumerate(track) if r["mass"] >= high)
    if first == 0 or last <= first:
        raise ValueError("unresolved crossing")
    window = track[first+1:last+1]
    return summarize(window, track[first]["mass"], track[last]["mass"])


def summarize(window, start, end):
    dt = [r["dt"] for r in window]
    wall = [r["wall"] for r in window]
    return [window[0]["step"], window[-1]["step"], len(window),
            start, end, window[-1]["temp"],
            sum(dt)/31557600, mean(dt), median(dt), mean(wall), median(wall),
            sum(wall), sum(dt)/sum(wall), mean(r["nit"] for r in window),
            sum(r["rejects"] for r in window)]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("run low high first last count start_Msun end_Msun end_T_K years mean_dt_s median_dt_s mean_wall_s median_wall_s total_wall_s sim_s_per_wall_s mean_iters rejects".split())
    for name, arg in zip(("nz100", "run110", "screened"), sys.argv[1:], strict=True):
        track = history(Path(arg))
        for lo, hi in [(.01, .4), (.01, .38), (.01, .1), (.1, .4), (.32, .4)]:
            if name == "screened" and lo < .32:
                continue
            data = interval(track, lo, hi)
            writer.writerow([name, lo, hi, *(f"{x:.8g}" for x in data)])
