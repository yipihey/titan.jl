"""Compare the outward speed, extent and energy on the red startup interval."""
import csv
import math
from dataclasses import dataclass
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from compare import FILES, YEAR, samples, time_average


@dataclass
class History:
    edge: float
    rows: list
    count: int
    values: dict
    clocks: list


def history(path):
    # Include the next accepted frame for quadrature, never for the peak.
    rows = list(samples(path, bracket=True))
    count = len(list(samples(path)))
    values = {"max_out_m_s": [r[-1] for r in rows],
              "plateau_out_msun": [], "plateau_out_erg": []}
    clocks = []
    with path.open() as stream:
        data = csv.DictReader(stream)
        initial = next(data)
        if (int(initial["step"]) != 0 or float(initial["time_s"]) != 0 or
                float(initial["time_lo_s"]) != 0 or int(initial["outward_faces"]) != 0):
            raise ValueError("Missing initial plateau")
        for (step, age, *_), row in zip(rows, data):
            if (int(row["step"]) != step or float(row["time_s"])/YEAR != age or
                    row["edge_pc"] != initial["edge_pc"]):
                raise ValueError("Inconsistent clock or changing plateau")
            clocks.append((float(row["time_s"]), float(row["time_lo_s"])))
            for key in ("plateau_out_msun", "plateau_out_erg"):
                x = float(row[key])
                if not 0 <= x < math.inf:
                    raise ValueError(f"Invalid {key} at step {step}")
                values[key].append(x)
    if len(clocks) != len(rows):
        raise ValueError("Incomplete plateau history")
    return History(float(initial["edge_pc"]), rows, count, values, clocks)


def statistics(history, label, common):
    rows, count = history.rows, history.count
    for key, series in history.values.items():
        k = series.index(max(series[:count]))
        weighted = time_average(label, [(r[0], r[1], x) for r,x in zip(rows, series, strict=True)])
        # Time zero has inward motion everywhere. All three positive parts vanish.
        t = [0.] + [r[1] for r in rows[:common]]
        v = [0.] + series[:common]
        mean = math.fsum((t[i]-t[i-1])*(v[i]+v[i-1])/2 for i in range(1,len(t))) / t[-1]
        yield [label, history.edge, key, count, rows[k][0], rows[k][1], series[k],
               *weighted[1:], common, t[-1], mean]


def chart(pair, common):
    from plot import header, label, panel
    header("First 15,000 years","Runs 54–55",960)
    ages = [[row[1]/1000 for row in h.rows[:h.count]] for h in pair]
    temp = [[row[2] for row in h.rows[:h.count]] for h in pair]
    def series(key, scale=1):
        return [[x/scale for x in h.values[key][:h.count]] for h in pair]
    for y, title, curves, spacing in (
            (130, "Central temperature (K)", temp, 5),
            (405, "Fastest outward face (m/s)", series("max_out_m_s"), 5),
            (680, "Outward kinetic energy inside 0.00907 pc (10³⁷ erg)", series("plateau_out_erg",1e37), 2)):
        start = math.floor(min(map(min,curves))/spacing)
        end = math.ceil(max(map(max,curves))/spacing)
        panel(y,title,ages,curves,range(0,16,3),range(start*spacing,(end+1)*spacing,spacing),
              "Time since mapping (thousand years)")
    age = pair[0].rows[common-1][1]
    label(72,940,f"Points mark accepted steps. Lines join samples. Step times agree through {age:,.0f} years.",size=14)
    print("</svg>")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trial", type=Path)
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    control, subset = history(FILES["Run 54–55"]), history(args.trial)
    if control.edge != subset.edge:
        raise ValueError("Different plateau radii")
    common = 0
    for a,b in zip(control.clocks[:control.count],subset.clocks[:subset.count]):
        if a != b:
            break
        common += 1
    if not common:
        raise ValueError("No shared first step")
    if args.plot:
        chart((control,subset),common)
        sys.exit(0)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["run", "edge_pc", "quantity", "steps", "peak_step", "peak_yr", "peak",
                  "start_yr", "end_yr", "lower", "linear", "upper",
                  "shared_steps", "shared_end_yr", "shared_mean_from_zero"])
    out.writerows(statistics(control,"54-55",common))
    out.writerows(statistics(subset,"59",common))
