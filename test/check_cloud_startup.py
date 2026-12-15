"""Compare complete early z=19 intervals on identical two-part clocks."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_boundary_work import records
from cloud_line_budget import budgets


def clock(row):
    return (int(float(row["step"])),float(row["time_s"]),float(row["time_lo_s"]))


def verify_live(folder,published,provenance,first,run):
    samples = [json.loads(line) for line in (folder/"live.jsonl").read_text().splitlines()]
    if len(samples)<3 or samples[0]["step"]!=first:
        raise ValueError("Need the starting frame and two automatic updates")
    previous = -1
    for frame in samples:
        step = frame["step"]
        if not (previous<step<len(published) and frame["count"]==step+1 and frame["index"]==step and
                frame["id"]==run and frame["provenance"]==provenance and frame["fields"]==133):
            raise ValueError("Mismatched live frame")
        if any(frame[k]!=float(published[step][k]) for k in ("step","T_c","dt_s")):
            raise ValueError("Live explorer and published diagnostics disagree")
        previous = step
    return previous


def compare_startup(base,trial,reference=None,continuation=None,*,run="run57"):
    if bool(reference)!=bool(continuation):
        raise ValueError("Supply both continuation folders")
    meta = dict(line.split(maxsplit=1)[::-1] for line in (trial/"prefix.sha256").read_text().splitlines())
    published = list(records(trial/"diagnostics.csv"))
    verify_live(trial,published,meta["provenance.json"],0,run)
    join = len(published)-1
    if continuation:
        published.extend(records(continuation/"diagnostics.csv"))
        last = verify_live(continuation,published,meta["provenance.json"],join,run)
        if last!=len(published)-1:
            raise ValueError("Live record does not end at the final observed frame")
    control = dict(line.split(maxsplit=1)[::-1] for line in (base/"prefix.sha256").read_text().splitlines())
    if any(meta[k]!=control[k] for k in ("Manifest.toml","config.toml","boundary.toml")):
        raise ValueError("Changed inputs")
    fields = list(records(trial/"start.csv"))
    if len(fields)!=49 or any(int(row["changed"])!=0 for row in fields):
        raise ValueError("Changed initial state")
    yield from interval_totals(base,trial,published,join,reference,continuation)


def interval_totals(base,trial,published,join,reference=None,continuation=None):
    """Integrate only after each solver and diagnostic time agrees."""
    start = join if continuation else 0
    stop = len(published)-1
    expected = list(map(clock,published))
    for label,folder,extra in (("control",base,reference),("trial",trial,continuation)):
        # Recompute the held and escaping line terms from stage powers.
        sources = [folder,extra] if extra else [folder]
        data = list(budgets(sources))[:stop]
        core = [row for src in sources for row in records(src/"core.csv")][:stop+1]
        if expected[0]!=(0,0.,0.) or list(map(clock,core))!=expected or list(map(clock,data))!=expected[1:]:
            raise ValueError("Control, trial, core and energy clocks must agree")
        solver = list(records(sources[-1]/"solver.csv"))[:stop-start]
        if list(map(clock,solver))!=expected[start+1:]:
            raise ValueError("Solver history does not cover the requested interval")
        data,core = data[start:],core[start:]
        def total(key,absolute=False):
            return math.fsum(abs(r[key]) if absolute else r[key] for r in data)
        yield dict(model=label,steps=len(data),time_s=data[-1]["time_s"],time_lo_s=data[-1]["time_lo_s"],
                   first_T_K=float(core[0]["centre_K"]),last_T_K=float(core[-1]["centre_K"]),
                   peak_dT12_K=max(abs(float(r["centre_minus_next_K"])) for r in core),
                   first_out_km_s=float(core[0]["max_u_km_s"]),last_out_km_s=float(core[-1]["max_u_km_s"]),
                   escaped_erg=total("escaped_erg"),line_abs_erg=total("held_minus_escaped_erg",True),
                   net_erg=total("imbalance_erg"),absolute_erg=total("imbalance_erg",True),
                   radiation_abs_erg=total("radiation_abs_erg"),
                   wall_after_first_s=math.fsum(float(r["wall_s"]) for r in solver[1:]),
                   gmres=sum(int(r["gmres"]) for r in solver),newton=sum(int(r["newton"]) for r in solver))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run",default="run57",help="Expected explorer ID of the trial")
    parser.add_argument("folders",type=Path,nargs="+")
    args = parser.parse_args()
    if len(args.folders) not in (2,4):
        parser.error("Supply both startup folders and optionally both continuations")
    result = list(compare_startup(*args.folders,run=args.run))
    writer = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
