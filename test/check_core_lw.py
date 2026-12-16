"""LW timestep influence and direct reaction sensitivity at identical cloud clocks."""
import math

from check_hot_stages import stages
from check_ir_coupled import C2, C_LIGHT, GAMMA
from check_lw_control import study
from check_lw_dose import BASE, band, clock, clock_after, mixed_contract, rows, save, snapshot
from check_mixed_lw import response

CLOUD = BASE/"transition/mixed/early292"
PARENT = CLOUD/"leg"


def accepted_stages(leg,qa):
    # Consume every attempted midpoint, including retries which have no
    # second stage. The luminosity exposure uses accepted pairs only.
    blocks=iter(stages(leg/"stages.csv"))
    scores=iter(study([leg]))
    for g in rows(qa/"lw-midpoints.csv"):
        tr_call,tr=next(blocks)
        assert float(tr[0]["theta"])==.5 and float(tr[0]["dt"])==float(g["dt"])*GAMMA
        if int(g["retry"]):
            assert g["accepted"]=="0"
            continue
        bdf_call,bdf=next(blocks)
        assert bdf_call==tr_call+1 and float(bdf[0]["theta"])==1.
        e=next(scores)
        assert (e["step"],e["attempt"],e["accepted"])==tuple(int(g[k]) for k in ("step","attempt","accepted"))
        assert float(g["dt"])==float(e["dt"])
        if e["accepted"]:
            yield e,g,tr,bdf
    assert next(blocks,None) is None and next(scores,None) is None


def intervals(folder,parts,*,adaptive=False):
    _,base = mixed_contract(200)
    previous = snapshot(PARENT/"checkpoint-291",base)
    ref, = rows(folder/"ref/steps.csv")
    if adaptive:
        leg,contract,qa=folder/"original",base,folder/"audit"
    elif parts==1:
        leg,contract,qa = PARENT,base,PARENT.parent/"checked"
    else:
        leg,qa = folder/f"x{parts}",folder/f"check-x{parts}"
        _,contract = mixed_contract(291,folder/"ref",parts,restart=(200,PARENT))
    steps = rows(leg/"steps.csv")[-parts:]
    accepted = (r for r in accepted_stages(leg,qa) if r[0]["step"]>291)
    group,factor = band(previous.config["radiation"]["edges_ev"])
    assert group==3 and len(steps)==parts
    for n,(step,(e,g,tr,bdf)) in enumerate(zip(steps,accepted,strict=True),292):
        now = snapshot(leg/f"checkpoint-{n}",contract)
        dt = float(step["dt"])
        assert n==int(step["step"])==e["step"]==int(g["step"])
        assert dt==float(e["dt"])==float(g["dt"])
        if not adaptive:
            assert e["attempt"]==1 and dt==float(ref["dt"])/parts
        elif n==292:
            assert clock(step)==clock(ref) and dt==float(ref["dt"])
        assert clock_after((previous.time,previous.time_lo),dt)==clock(step)==(now.time,now.time_lo)
        assert previous.config==now.config and previous.state["r"]==now.state["r"]
        assert e["peak"]==float(step["err_est"]) and g["retry"]=="0"
        before,after = previous.state,now.state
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
    if not adaptive:
        assert clock(steps[-1])==clock(ref)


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
