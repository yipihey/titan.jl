"""LW timestep influence and direct reaction sensitivity at identical cloud clocks."""
from collections import deque
import math

from check_hot_stages import stages
from check_ir_coupled import C2, C_LIGHT, GAMMA
from check_lw_control import study
from check_lw_dose import BASE, band, clock, clock_after, mixed_contract, rows, save, snapshot
from check_mixed_lw import response

CLOUD = BASE/"transition/mixed/early292"
PARENT = CLOUD/"leg"


def intervals(folder,parts):
    _,base = mixed_contract(200)
    previous = snapshot(PARENT/"checkpoint-291",base)
    ref, = rows(folder/"ref/steps.csv")
    if parts==1:
        leg,contract,qa = PARENT,base,PARENT.parent/"checked"
    else:
        leg,qa = folder/f"x{parts}",folder/f"check-x{parts}"
        _,contract = mixed_contract(291,folder/"ref",parts,restart=(200,PARENT))
    # Original leg includes an earlier retry. The selected tail has none.
    steps = rows(leg/"steps.csv")[-parts:]
    scores = list(study([leg]))[-parts:]
    guard = rows(qa/"lw-midpoints.csv")[-parts:]
    blocks = iter(deque(stages(leg/"stages.csv"),maxlen=2*parts))
    group,factor = band(previous.config["radiation"]["edges_ev"])
    assert group==3 and len(steps)==parts
    for n,(step,e,g) in enumerate(zip(steps,scores,guard,strict=True),292):
        now = snapshot(leg/f"checkpoint-{n}",contract)
        dt = float(step["dt"])
        assert n==int(step["step"])==e["step"]==int(g["step"])
        assert (e["attempt"],e["accepted"],g["attempt"],g["accepted"])==(1,1,"1","1")
        assert dt==float(ref["dt"])/parts==float(e["dt"])==float(g["dt"])
        assert clock_after((previous.time,previous.time_lo),dt)==clock(step)==(now.time,now.time_lo)
        assert previous.config==now.config and previous.state["r"]==now.state["r"]
        assert e["peak"]==float(step["err_est"]) and g["retry"]=="0"
        before,after = previous.state,now.state
        tr_call,tr = next(blocks)
        bdf_call,bdf = next(blocks)
        assert bdf_call==tr_call+1 and float(tr[0]["theta"])==.5 and float(bdf[0]["theta"])==1.
        post = response(now,extrapolate=True)
        data = []
        for i,k in enumerate(post):
            a,b = tr[5*i+1],bdf[5*i+1]
            assert all(int(r["group"])==3 and int(r["shell"])==i+1 for r in (a,b))
            assert float(a["dt"])==dt*GAMMA and float(b["dt"])==dt*C2
            lo,mid,hi = before["E_3"][i],float(a["energy"]),after["E_3"][i]
            assert float(a["old_energy"])==lo and float(b["energy"])==hi
            assert all(0<=v<math.inf for v in (lo,mid,hi))
            assert float(b["opacity"])>=0 and float(b["cs"])>0
            temps = before["T"][i],float(a["temperature"]),after["T"][i]
            # Only the endpoint column can be reconstructed. No estimate
            # assumes that it applies at the intermediate radiation stage.
            incident = dt*factor*((1-C2)*(.5*lo+.5*mid)+C2*hi)
            lag = dt*abs(hi-lo)
            data.append(dict(zone=i+1,valid=int(10<=min(temps) and max(temps)<=1e4),
                shield=k/factor,unshielded=dt*factor*hi,direct=dt*k*hi,incident=incident,
                held=lag*k,absorption=lag*C_LIGHT*float(b["opacity"])/float(b["cs"])**2,
                dlog_h2=math.log(after["x_chem_2"][i]/before["x_chem_2"][i])))
        valid = [r for r in data if r["valid"]]
        assert valid
        result = dict(parts=parts,step=n,dt=dt,peak=e["peak"],lw=float(e["LW"]),ir=float(e["IR"]),
                      driver=e["other"],without_lw=e["without_lw"],mid_lw=float(g["lw"]),
                      mid_without_lw=float(g["without_lw"]),mid_limit=float(g["limit"]),
                      outside=len(data)-len(valid))
        for key in ("incident","held","direct","absorption"):
            for prefix,region in (("",data),("valid_",valid)):
                worst = max(region,key=lambda r:r[key])
                result[prefix+key]=worst[key]
                result[prefix+key+"_zone"]=worst["zone"]
        yield result,data
        previous = now
    assert clock(steps[-1])==clock(ref) and next(blocks,None) is None


def audit_lw(folder,out,levels):
    trials,summary=[],[]
    for parts in levels:
        history = list(intervals(folder,parts))
        scores = [row for row,_ in history]
        trials.extend(scores)
        shell = [data[13] for _,data in history]
        assert all(x["valid"] and x["zone"]==14 for x in shell)
        summary.append(dict(parts=parts,seconds=math.fsum(r["dt"] for r in scores),
            changed=sum(r["peak"]!=r["without_lw"] for r in scores),
            midpoint_retries=sum(r["mid_without_lw"]>r["mid_limit"] for r in scores),
            peak_lw=max(r["lw"] for r in scores),peak_mid_lw=max(r["mid_lw"] for r in scores),
            max_absorption=max(r["absorption"] for r in scores),
            max_valid_absorption=max(r["valid_absorption"] for r in scores),
            held_sum=math.fsum(r["held"] for r in scores),
            valid_held_sum=math.fsum(r["valid_held"] for r in scores),
            shell14_incident=math.fsum(r["incident"] for r in shell),
            shell14_direct=math.fsum(r["direct"] for r in shell),
            shell14_held=math.fsum(r["held"] for r in shell),
            shell14_dlog_h2=math.fsum(r["dlog_h2"] for r in shell)))
    save(out/"lw.csv",trials)
    save(out/"lw-summary.csv",summary)
