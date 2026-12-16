"""Audit raw rays, transfer, local absorption and retained angular history."""
from pathlib import Path
import math
import re
import subprocess
import sys
import tomllib

from check_ir_coupled import B, C2, C_LIGHT, GAMMA, clock_after, fields, rows, save, shell_volume
from check_scatter_window import BASE, clock, digest, snapshot
from cloud_ir_profile import weights


def saved_shift(path, count):
    text = subprocess.check_output(["h5dump","-m","%.17g","-y","-d","/shift",path],text=True)
    shape, = re.findall(r"DATASPACE\s+SIMPLE\s*\{\s*\(\s*(\d+),\s*100\s*\)", text)
    assert int(shape)==count
    body, = re.findall(r"DATA \{\n(.*?)\n\s*\}",text,re.S)
    data = list(map(float,body.split(",")))
    assert len(data)==count*100 and all(math.isfinite(x) for x in data)
    return data


def interval(data, stage, row, scalar, stored, volumes, bath):
    f = {k[2:]:x for k,x in data.items() if k.startswith(f"{stage}/")}
    dt=float(row["dt"])
    assert f["stored"]==stored and f["bath"]==bath
    h=f["h"]
    assert h==C_LIGHT*(GAMMA*dt*(1+B) if stage==1 else C2*dt)
    assert 0<f["pieces"]<=128*10100 and 0<=f["depth"]
    old=scalar
    scalar=f["scalar"]
    if stage==1:
        scalar=[x+B*(x-y) for x,y in zip(scalar,old,strict=True)]
    physical=f["transport"]
    raw=f["power_c"]
    extra=[p-q for p,q in zip(physical,raw,strict=True)]
    assert physical[0]==raw[0]==0 and extra[-1]==0
    if f["depth"]<=0.1:
        assert all(x==0 for x in extra+f["shift"]+f["change"])
    shells=[]
    for k,V in enumerate(volumes):
        ray=f["ray"][k]
        end=f["energy"][k]
        change=f["change"][k]
        mean=f["average"][k]
        assert end==ray+f["shift"][k]
        assert bath+min(end,scalar[k],mean+change,ray)>0.
        assert 0<=bath/3+f["pressure"][k]<=bath+mean
        chi,sigma=f["χ"][k],f["scatter"][k]
        assert chi>=0 and sigma>=0
        tau=h*(chi-sigma)
        forcing=-h*(extra[k+1]-extra[k])/V
        w,v=weights(tau) if forcing or change else (1.,0.5)
        assert math.isclose(f["shift"][k],w*forcing,rel_tol=16*math.ulp(1.))
        correction=tau*change
        defect=h*sigma*(f["first"][k]-mean)
        residual=h/C_LIGHT*f["residual"][k]
        terms=[V*ray,-V*stored[k],h*raw[k+1],-h*raw[k],V*h*chi*mean,-V*h*f["q"][k]]
        gross=math.fsum(map(abs,terms))
        gap=math.fsum(terms)
        assert abs(gap)<=64*math.ulp(1.)*gross
        scalar_gap=math.fsum([V*scalar[k],-V*old[k],h*physical[k+1],-h*physical[k],
                             *terms[-2:],V*defect,V*correction,-residual])
        total=bath+end
        carry=old[k]-stored[k]
        added=(scalar[k]-end)-carry
        shells.append(dict(step=int(row["step"]),stage=stage,zone=k+1,
            depth=f["depth"],tau=tau,forcing=forcing,shift=f["shift"][k],change=change,
            absorption=correction,volume=V,scatter=defect/(bath+ray),
            residual=residual/(V*total),raw_gap=gap,scalar_gap=scalar_gap,
            mean_error=(change-v*forcing)/(bath+mean),added=added/total,
            inherited=carry/total,accumulated=(scalar[k]-end)/total,
            closure=(added+defect-residual/V+correction+f["shift"][k]-forcing)/total))
    def peak(name):
        return max(abs(r[name]) for r in shells)
    assert peak("scatter")==f["defect"]
    info=dict(step=int(row["step"]),stage=stage,depth=f["depth"],
        faces=sum(x!=0 for x in extra),passes=int(f["pass"]),
        abs_erg=math.fsum(r["volume"]*r["absorption"] for r in shells),
        force_l1=math.fsum(abs(r["volume"]*r["forcing"]) for r in shells),
        raw_l1=math.fsum(abs(r["raw_gap"]) for r in shells),
        scalar_l1=math.fsum(abs(r["scalar_gap"]) for r in shells))
    for key in ("scatter","residual","mean_error","added","inherited","accumulated","closure"):
        info[key]=peak(key)
    return scalar,f["energy"],info,shells


EXPERIMENTS={
    "clear-lw": ("unshielded_pair_parent", ("clear_lw_trial.jl",)),
    "thermal": ("thermal_parent", ("thermal_midpoint.jl","thermal_trial.jl")),
    "integral": ("integral_parent", ("ir_integral_trial.jl","ir_integral_row.jl")),
}


def mixed_contract(parent, reference=None, parts=1, *, restart=None, method=None):
    if method is not None:
        assert method in EXPERIMENTS or method=="continuation"
        assert restart is not None and reference is None
    origin=parent if restart is None else restart[0]
    source=BASE/f"through{10*((origin+9)//10)}"/f"checkpoint-{origin}"
    contract=tomllib.loads((BASE/"contract.toml").read_text())
    initial=snapshot(source,contract)
    script=Path(__file__).resolve().parents[1]/"scripts"
    contract.update(format="titan-mixed-characteristics-v1",ancestor=digest(source/"stream.h5"))
    for name in ("ir_mixed_trial","ir_mixed_increment","ir_mixed_response","ir_transport_power",
                 "stream_scatter_adaptive","ir_scatter_acceleration","stream_mixed_probe"):
        contract["methods"][name+".jl"]=digest(script/(name+".jl"))
    if restart is not None:
        assert origin<parent
        path=restart[1]/f"checkpoint-{parent}"
        resumed=snapshot(path,contract)
        assert resumed.config==initial.config and resumed.state["r"]==initial.state["r"]
        initial=resumed
        restart_hash=digest(path/"stream.h5")
    if reference is not None:
        assert parts>1 and parts&(parts-1)==0
        driver="ir_mixed_refine.jl" if restart is None else "ir_refine_restart.jl"
        contract["refinement"]=dict(reference=digest(reference/"steps.csv"),parts=parts,
                                    driver=digest(script/driver))
        if restart is not None:
            contract["refinement"]["restart"]=restart_hash
    else:
        assert parts==1
        if restart is not None and method!="continuation":
            key,files=EXPERIMENTS[method or "integral"]
            for name in files:
                contract["methods"][name]=digest(script/name)
            contract[key]=restart_hash
    return initial,contract


def audit(series,trial,parent,last,out,*,reference=None,parts=1,lw_project=None,origin=None,method=None,
          guarded=False, reuse=False, workspace=False):
    assert not guarded or lw_project is not None
    restart_from = None if origin is None else (origin,series)
    initial,contract=mixed_contract(parent,reference,parts,restart=restart_from,method=method)
    if workspace:
        assert method=="continuation" and not reuse and lw_project is None
        name="mixed_ir_workspace.jl"
        contract["methods"][name]=digest(Path(__file__).resolve().parents[1]/"scripts"/name)
    if reuse:
        assert reference is None and method is None and not guarded
        name="reuse_frozen_ir.jl"
        contract["methods"][name]=digest(Path(__file__).resolve().parents[1]/"scripts"/name)
    if method=="thermal":
        assert last==parent+1
    if method=="clear-lw":
        probe,=rows(trial/"unshielded.csv")
        assert parent+1==last==int(probe["step"]) and int(probe["calls"])>int(probe["dual"])>0
    if lw_project is not None:
        assert reference is None
        script=Path(__file__).resolve().parents[1]/"scripts"
        for name in ("ir_mixed_lw","cloud_lw_native","cloud_gas_rows","stream_lw_block","stream_lw_response"):
            contract["methods"][name+".jl"]=digest(script/(name+".jl"))
        contract["trial"]=dict(native_lw=True,parent=contract["ancestor"])
        if guarded:
            contract["methods"]["lw_predictor_guard.jl"]=digest(script/"lw_predictor_guard.jl")
            contract["trial"]["lw_prediction_dose"]=True
        # Only the native predictor and preconditioner sources may change.
        for name in ("ActiveSet","AngularPreconditioner","GMRES","NewtonKrylov","NewtonScaling"):
            file=f"src/solver/{name}.jl"
            actual=digest(lw_project/file)
            assert contract["solver"].get(file)!=actual
            contract["solver"][file]=actual
    if reference is not None:
        targets=rows(reference/"steps.csv")
        assert last-parent<=len(targets)*parts
    data=fields(series/f"step-{parent}.h5",mixed=origin is not None)
    assert all(data[k]==initial.state[k] for k in ("T","rho","r","u","w"))
    r=data["r"]
    bath=data["2/bath"]
    assert data["2/scalar"]==[(e-bath)+lo for e,lo in zip(initial.state["E_1"],initial.state["ir_lo"],strict=True)]
    volumes=[shell_volume(x,y) for x,y in zip(r[:-1],r[1:],strict=True)]
    previous=(initial.time,initial.time_lo)
    scalar,stored=data["2/scalar"],data["2/energy"]
    steps,restart,work=(rows(trial/name) for name in ("steps.csv","restart.csv","work.csv"))
    assert 0<last-parent<=min(map(len,(steps,restart,work)))
    summary,corrections,states=[],[],[]
    history=[]
    if origin is not None:
        entry, = (r for r in rows(series/"restart.csv") if int(r["step"])==parent)
        history = saved_shift(series/f"checkpoint-{parent}/stream.h5",int(entry["slabs"]))
        assert data["2/shift"] == history[-len(volumes):]
    for j in range(last-parent):
        k=parent+j+1
        row,bundle,cost=steps[j],restart[j],work[j]
        assert k==int(row["step"])==int(bundle["step"])==int(cost["step"])
        assert row["calls"]==cost["calls"]
        assert 2*int(cost["calls"])<=int(cost["sweeps"])<=int(cost["calls"])*int(cost["peak"])
        assert clock_after(previous,float(row["dt"]))==clock(row)
        previous=clock(row)
        if reference is not None:
            target=targets[j//parts]
            assert float(row["dt"])==float(target["dt"])/parts
            if (j+1)%parts==0:
                assert previous==clock(target)
        checkpoint=trial/f"checkpoint-{k}"
        snap=snapshot(checkpoint,contract)
        assert initial.config==snap.config and (snap.time,snap.time_lo)==previous
        data=fields(trial/f"step-{k}.h5",mixed=True)
        assert data["r"]==r and all(data[x]==snap.state[x] for x in ("r","rho","T","u","w"))
        assert data["flux"]==snap.state["F_1"] and data["xH2"]==snap.state["x_chem_2"]
        assert data["2/scalar"]==[(e-bath)+lo for e,lo in zip(snap.state["E_1"],snap.state["ir_lo"],strict=True)]
        assert float(row["balance"])<=snap.config["solver"]["h2_coupling_tol"]
        for i in (1,2):
            scalar,stored,entry,shells=interval(data,i,row,scalar,stored,volumes,bath)
            assert entry["scatter"]<=snap.config["solver"]["newton_tol"]
            summary.append(entry)
            corrections.extend(s for s in shells if s["forcing"] or s["change"])
            if data[f"{i}/h"]>2*r[-1]:
                history.clear()
            history.extend(data[f"{i}/shift"])
        saved=saved_shift(checkpoint/"stream.h5",int(bundle["slabs"]))
        if origin is None:
            assert saved[-len(history):]==history and not any(saved[:-len(history)])
        else:
            assert saved == history
        states.append(dict(step=k,time=previous[0],low=previous[1],dt=float(row["dt"]),
            centre_T=data["T"][0],centre_rho=data["rho"][0],centre_h2=data["xH2"][0],
            checkpoint=digest(checkpoint/"stream.h5"),angular=bundle["angular"]))
    out.mkdir()
    save(out/"states.csv",states)
    save(out/"intervals.csv",summary)
    if corrections:
        save(out/"mixed.csv",corrections)


if __name__=="__main__":
    if not __debug__ or len(sys.argv) not in (6,8,9):
        raise SystemExit("Expected SERIES TRIAL PARENT LAST NEW_DIR [REFERENCE PARTS [ORIGIN] | --lw-project PATH | (--integral | --clear-lw | --continuation | --thermal) ORIGIN]")
    options={}
    if len(sys.argv)>=8:
        if sys.argv[6] in ("--integral","--clear-lw","--continuation","--thermal"):
            assert len(sys.argv)==8
            options=dict(origin=int(sys.argv[7]),method=sys.argv[6][2:])
        elif sys.argv[6]=="--lw-project":
            assert len(sys.argv)==8
            options=dict(lw_project=Path(sys.argv[7]))
        else:
            options=dict(reference=Path(sys.argv[6]),parts=int(sys.argv[7]))
            if len(sys.argv)==9:
                options["origin"]=int(sys.argv[8])
    audit(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),Path(sys.argv[5]),**options)
