"""Check adaptive angular trials at the same two-part clock and with identical gas inputs."""
from math import fsum, isclose
from pathlib import Path
import subprocess
import sys

from check_compensated_exchange import interval
from check_growth_window import trajectory
from check_hot_proposal import exposures, targets
from cloud_spectrum import check
from compare_cloud_states import checkpoint_config, differences, read
from compare_projection_window import records, save, summary
from refinement_cost import stamp


def compare_trials(window, data, out):
    root = window/"cloud"
    prev, original, dt = interval(root,(1041,1044,1042))
    clock = targets(stamp(prev,"time"),dt,1)
    reference = window/"precision/initial.h5"
    cfg, t, initial = read(reference,precise=True)
    settings = checkpoint_config(cfg)
    out.mkdir()
    paths, fields, work, changes = {}, {}, [], []
    for p in (1,2,4):
        folder = data/f"pilot{p}"
        start = folder/"initial.h5"
        cfg, epoch, values = read(start,precise=True)
        trial = checkpoint_config(cfg)
        check(trial["radiation"].pop("ir_rings",1)==p and trial==settings,"Changed settings")
        check(epoch==t and values==initial,"Changed starting fields")
        steps, path = trajectory(root,folder/"1",1042,prev,original,anchor=start,targets=clock)
        paths[p] = path
        if p==1:
            subprocess.run(["h5diff","-q",window/"precision/1/trial-1043.h5",path],check=True)
        fields[p] = read(path,precise=True)[2]
        row = summary(p,steps)
        costs = list(records(folder/"1/cost.csv"))
        work.append(dict(**row,compile_s=fsum(float(r["compile_s"]) for r in costs),
                         rss_bytes=max(int(r["peak_rss_bytes"]) for r in costs),
                         allocated_bytes=sum(int(r["bytes"]) for r in costs)))
        for q in fields:
            if q==p:
                continue
            for key in ("T","rho","u","x_chem_2","F_1","E_1","E_3","h2_pops"):
                low = None
                if key.startswith("E_"):
                    i = int(key[2:])-1
                    low = tuple(fields[a]["radiation_lo"][i::settings["radiation"]["ngroups"]] for a in (q,p))
                elif key=="rho" and "rho_lo" in fields[q]:
                    low = fields[q]["rho_lo"], fields[p]["rho_lo"]
                changes.append(dict(coarse=q,fine=p,**differences(dt,key,fields[q][key],fields[p][key],low)))
    save(out/"work.csv",work)
    save(out/"profiles.csv",changes)
    save(out/"lw.csv",exposures(reference,paths,dt))
    surface = list(records(data/"budget/boundary.csv"))
    faces = list(records(data/"budget/faces.csv"))
    result = []
    for r in work:
        p = r["path"]
        rows = [s for s in surface if int(s["p"])==p]
        active = [s for s in faces if int(s["p"])==p]
        check([(int(s["seq"]),float(s["theta"])) for s in rows]==
              [(i,h) for i in range(1,r["steps"]+1) for h in (.5,1.)],"Missing surface measurements")
        check(len(active)==43*len(rows) and isclose(fsum(float(s["seconds"]) for s in rows),dt,
              rel_tol=len(rows)*sys.float_info.epsilon),"Missing stages")
        for s in rows:
            check(float(s["least"])>=0 and float(s["T"])==54.5,"Bad radiation history")
            terms = [float(s[k]) for k in ("comoving","pressure","advection","band_edge")]
            check(abs(fsum(terms)-float(s["net"]))<=8*sum(map(abs,terms))*sys.float_info.epsilon,
                  "Inconsistent frame transform")
        end = rows[-1]
        peak = max(active,key=lambda x:abs(float(x["residual"])))
        result.append(dict(p=p,incident=end["incident"],net=end["net"],angular=end["angular"],
            min_net=min(float(s["net"]) for s in rows),max_net=max(float(s["net"]) for s in rows),
            min_intensity=min(float(s["least"]) for s in rows),max_residual=abs(float(peak["residual"])),
            **{f"{k}_{s['face']}":s[k] for s in active[-43:] if int(s["face"]) in (32,33)
               for k in ("comoving","lab","transported","weight")}))
    save(out/"flux.csv",result)


if __name__=="__main__":
    compare_trials(*map(Path,sys.argv[1:]))
