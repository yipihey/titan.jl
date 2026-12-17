"""Screen a continuous cloud history for cumulative LW exposure.

Extract only the fields needed for a repeatable endpoint calculation.
Rate interpolation cannot bound an unresolved flash or heating feedback.
"""
import gzip
import json
import math
from pathlib import Path
import sys
import tomllib
from types import SimpleNamespace

from check_lw_dose import measure
from cloud_prefix import clock_after, file_digest
from compare_cloud_states import checkpoint_config, read
from compare_projection_window import records, save
from lw_budget import band
from refinement_cost import stamp

FIELDS = ("r","rho","T","x_chem_2","Y_nuc_1","Y_nuc_2","E_3")


def extract(root, end, target):
    config = tomllib.loads((root/"config.toml").read_text())
    assert end > 0 and end <= tomllib.loads((root/"latest.toml").read_text())["step"]
    solver = records(root/"solver.csv")
    with gzip.open(target,"xt") as f:
        print(json.dumps(dict(config=config, end=end, provenance=file_digest(root/"provenance.json"))),file=f)
        for n in range(end+1):
            path = root/"ck"/f"ck_{n:09d}.h5"
            sha = file_digest(path)
            cfg, epoch, data = read(path,precise=True)
            assert sha == file_digest(path) and checkpoint_config(cfg)==config
            dt = 0.
            if n:
                row = next(solver)
                assert n==int(row["step"]) and epoch==stamp(row,"time")
                dt = float(row["dt_s"])
            print(json.dumps(dict(step=n,dt=dt,time=epoch,sha256=sha,
                                  state={k:data[k] for k in FIELDS}),allow_nan=False),file=f)


def audit(source):
    with gzip.open(source,"rt") as f:
        header = json.loads(next(f))
        cfg = header["config"]
        group, factor = band(cfg["radiation"]["edges_ev"])
        assert group==3 and cfg["radiation"]["enabled"]
        previous = None
        exposures, changes = [], []
        for i in range(header["end"]+1):
            row = json.loads(next(f))
            assert i == row["step"]
            dt = row["dt"]
            current = SimpleNamespace(state=row["state"],config=cfg,time=tuple(row["time"]))
            if previous is not None:
                assert dt>0 and clock_after(previous.time,dt)==current.time
                assert current.state["r"]==previous.state["r"]
                dose = measure(i,dt,previous,current)
                free = dt*factor*max(max(s.state["E_3"]) for s in (previous,current))
                assert math.isfinite(free) and free>=dose["peak"]>=0
                exposures.append(dose["peak"])
                changes.append(dose["held"])
                yield dict(**dose,free=free,cumulative=math.fsum(exposures),
                           held_sum=math.fsum(changes),time_s=current.time[0],
                           time_lo_s=current.time[1],max_K=max(current.state["T"]))
            previous = current
        assert not f.read()


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    source, result, *extra = sys.argv[1:]
    if extra:
        root, end = extra
        extract(Path(root),int(end),source)
    save(Path(result),audit(source))
