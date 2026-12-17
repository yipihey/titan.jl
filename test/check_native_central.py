"""Check a native central_window replay against the original committed steps."""
import csv
import math
from pathlib import Path
import sys

from central_h2_budget import tracer_change, GAMMA, C2, B
from check_cloud_momentum import balance, records
from check_weak_cloud_step import same_state, require, state
from cloud_stage_sources import contributions


def verify(reference, replay):
    rows = records(replay/"solver.csv")
    ledger = reference/"pin" if (reference/"pin/prefix.sha256").is_file() else reference
    original = {int(row["step"]):row for row in records(ledger/"solver.csv")}
    n = int(rows[0]["step"])-1
    same_state(reference,replay,n)
    def physical(i):
        return state(reference/f"ck/ck_{i:09d}.h5",precise=True)[2]
    prev = physical(n)
    faces = iter(records(replay/"face.csv"))
    for step,central in zip(rows,records(replay/"central.csv"),strict=True):
        n += 1
        same_state(reference,replay,n)
        require(int(step["step"])==n and all(v==original[n][k] for k,v in step.items()
                if k!="wall_s") and step["mode"]=="trbdf2","Changed solver decisions")
        def check(row):
            require(all(step[k]==row[k] for k in ("step","time_s","time_lo_s","dt_s")),
                    "Changed step or clock")
        check(central)
        c = {k:float(v) for k,v in central.items()}
        dt = c["dt_s"]
        stages = []
        for label in ("midpoint","endpoint"):
            row = next(faces)
            check(row)
            require(row.pop("stage")==label,"Wrong stage")
            stages.append({k:float(v) for k,v in row.items()})
        forces = balance(*stages,dt)
        final = physical(n)
        for tag,s,u in (("initial",prev,stages[0]["old_u"]),("final",final,stages[1]["new_u"])):
            require((c[tag+"_x"],c[tag+"_T"],c[tag+"_rho"],u)==
                    (s["x_chem_2"][0],s["T"][0],s["rho"][0],s["u"][1]),"State mismatch")
        def weighted(key):
            return dt*math.fsum((GAMMA*(1+B)*key("tr_"),C2*key("end_")))
        dm, mix, chem = [weighted(lambda p:c[p+k]) for k in ("in_g_s","mix_g_s","chem_g_s")]
        adv = weighted(lambda p:c[p+"in_g_s"]*c[p+"face_x"])
        tracer = tracer_change(c["initial_g"],c["initial_x"],c["final_g"],c["final_x"],
                               dm,adv,mix,chem)
        yield dict(step=n,time_s=c["time_s"],time_lo_s=c["time_lo_s"],dt_s=dt,
                   initial_x=c["initial_x"],final_x=c["final_x"],**tracer,**forces)
        prev = final
    require(next(faces,None) is None,"Extra momentum stages")


def checked_budget(reference,replay):
    rows = list(verify(reference,replay))
    if (replay/"rates.csv").is_file():
        for row,chem in zip(rows,contributions(reference,replay),strict=True):
            require(row["step"]==chem["step"] and row["chemistry_x"]==chem["net_x"],
                    "Integrated chemistry disagrees with the tracer")
    return rows


if __name__=="__main__":
    rows = checked_budget(*map(Path,sys.argv[1:]))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
