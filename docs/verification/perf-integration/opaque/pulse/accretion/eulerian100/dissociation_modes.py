"""Compare the first collapse passage with explicit BE accounting."""
import csv
import json
import math
from pathlib import Path
import struct
import sys

from collapse import MH
from compare import rows
from profiles import checkpoint

LIMITS = (1e-12, 1e-11, 1e-8, 1e-3, 0.01, 0.015, 0.02, 0.05)


def samples(root, nz):
    if nz == 100:
        for r in rows(root/"steps_eulerian.csv"):
            yield (int(r["step"]), r["mode"], *[float(r[k]) for k in
                   ("dt_s","wall_s","rho_c","T_c","xH2_c","xHp_c")])
        return
    folder = root/"export"
    meta = json.loads((folder/"frames.json").read_text())
    names = [k for k,_ in meta["fields"]]
    indices = [names.index(k) for k in ("xH2","xHp")]
    diag = iter(rows(root/"diagnostics.csv"))
    if float(next(diag)["step"]) != 0:
        raise ValueError("missing initial frame")
    with (folder/"frames.f32").open("rb") as stream:
        for r in rows(root/"solver.csv"):
            i = int(r["step"])
            d = next(diag)
            f = meta["frames"][i]
            if f["n"]!=nz or f["s"][meta["scalars"].index("step")]!=i or float(d["step"])!=i:
                raise ValueError("misaligned profile")
            x = []
            for j in indices:
                stream.seek(f["off"]+4*nz*j)
                x.append(struct.unpack("<f",stream.read(4))[0])
            yield (i,r["mode"],float(r["dt_s"]),float(r["wall_s"]),
                   MH*10**float(d["logn_c"]),float(d["T_c"]),*x)


def intervals(stream, limits=LIMITS):
    if len(limits)<2 or not all(0<x<y for x,y in zip(limits,limits[1:])):
        raise ValueError("invalid density limits")
    target = 0
    window = []
    prev = None
    for i,row in enumerate(stream,1):
        step,mode,dt,wall,rho,T,h2,hp = row
        if (step!=i or mode not in ("trbdf2","be","be_fallback")
                or not all(map(math.isfinite,row[2:])) or min(dt,wall,rho,T)<=0
                or not (0<=h2<=1 and 0<=hp<=1)):
            raise ValueError(f"invalid step {i}")
        if target:
            window.append(row)
        if rho >= limits[target]:
            if prev is None or prev[4]>=limits[target]:
                raise ValueError("unresolved crossing")
            a = math.log(limits[target]/prev[4])/math.log(rho/prev[4])
            state = [(1-a)*x+a*y for x,y in zip(prev[5:],row[5:])]
            if target:
                # The start crossing lies in the preceding accepted step,
                # the end in the current step. Never subtract rounded clocks.
                be = [r for r in window if r[1]!="trbdf2"]
                t = math.fsum(r[2] for r in window)
                cost = math.fsum(r[3] for r in window)
                yield [limits[target-1],limits[target],window[0][0],i,len(window),
                       len(be),sum(r[1]=="be_fallback" for r in be),
                       math.fsum(r[2] for r in be)/t, t,cost,t/cost,
                       prev[4],rho,*state,t-dt,t+start_dt,
                       t+(1-start_fraction)*start_dt-(1-a)*dt]
            start_dt, start_fraction = dt, a
            target += 1
            window = []
            if target==len(limits):
                return
        prev = row
    raise ValueError("incomplete density range")


if __name__=="__main__":
    fresh, archive, parent = map(Path,sys.argv[1:])
    out = csv.writer(sys.stdout,lineterminator="\n")
    out.writerow("run low high first last steps be_total fallback be_time_share dt_s wall_s throughput rho_left rho_right T_K xH2 xHp min_s max_s interpolated_s".split())
    for name,p,n in [("fresh100",fresh,100),("archive100",archive,100),("run108",parent,209)]:
        track = []
        for row in samples(p,n):
            track.append(row)
            if row[4]>=LIMITS[-1]:
                break
        # Bracket the full plateau directly so the intermediate crossing
        # uncertainty is not counted twice.
        for record in (*intervals(track), *intervals(track, (0.015, 0.05))):
            if n==209:
                # Cross-check both endpoints against the solver checkpoint.
                for step in (record[3]-1, record[3]):
                    _,(x,) = checkpoint(p,step,n,("x_chem",))
                    r = track[step-1]
                    if struct.pack("<ff",x[1],x[0])!=struct.pack("<ff",*r[6:]):
                        raise ValueError("chemistry and frame disagree")
            out.writerow([name,*(f"{v:.10g}" for v in record)])
