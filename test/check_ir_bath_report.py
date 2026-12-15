"""Cross-check the switch-on reference and collect the six cold cloud trials."""
from decimal import localcontext
import math
from pathlib import Path
import subprocess
import sys

from check_ir_bath import Emission, geometry, pinned_provenance, ray_grid, rows, save
from compare_cloud_states import read


def switch(root,trial):
    _,r,_,shells=ray_grid(root/"ck/ck_000000000.h5")
    n=len(shells)
    r=[x/r[-1] for x in r]
    grid=geometry(r,1,n)
    samples=rows(trial/"verified.csv")
    for k in (90,100):
        values=[x for x in samples if int(x["source"])==k and x["kind"]=="constant"
                and x["parts"]==x["bins"]=="1"]
        assert [int(x["i"]) for x in values]==list(range(1,24))
        for x in values:
            field=Emission(n)
            t=float(x["t"])
            field.append(t,[float(i<k) for i in range(n)],[0.]*n)
            a,b=field.escape(grid)
            assert a==b
            # Independent integrations of the same annuli. Compare on
            # the unit emitted-energy scale, also when no light arrives.
            assert abs(a/((4*math.pi/3)*r[k]**3*t)-float(x["native"]))<64*math.ulp(1.)
    return samples


def compare(trial,signals):
    """Compare the two alternative histories at identical solver clocks."""
    for goal in range(1,24):
        for bins in (1,2):
            subset=[x for x in signals if x["goal"]==goal and x["bins"]==bins]
            assert [x["method"] for x in subset]==["constant","shape","fit"]
            for x in subset:
                method,step=x["method"],x["step"]
                config,t,state=read(trial/method/f"bins-{bins}"/f"trial-{step}.h5",precise=True)
                if method=="constant":
                    cfg,clock,ref=config,t,state
                    continue
                assert cfg==config and clock==t and state["r"]==ref["r"]
                rec=dict(method=method,bins=bins,goal=goal,step=step)
                for key in ("rho","T","x_chem_2","u","w"):
                    diff=[abs(a-b) for a,b in zip(ref[key],state[key],strict=True)]
                    if key in ("rho","T","x_chem_2"):
                        assert min(ref[key])>0
                        diff=[d/a for d,a in zip(diff,ref[key],strict=True)]
                    rec[key]=max(diff)
                    rec[key+"_index"]=diff.index(max(diff))+1 if max(diff) else None
                yield rec


def collect(root,pin,trial,out):
    pinned_provenance(root,pin,range(24))
    pulses=switch(root,trial)
    summaries,signals,escape,stages,steps,costs=[],[],[],[],[],[]
    times=rows(trial/"times.csv")
    assert len(times)==23
    for kind in ("constant","shape","fit"):
        for bins in (1,2):
            directory=trial/kind/f"bins-{bins}"
            path=directory/"final"
            tag=dict(method=kind,bins=bins)
            seq=rows(directory/"sequence.csv")
            cost=rows(directory/"cost.csv")
            data=rows(path/"escape.csv")
            checks=rows(path/"stages.csv")
            if kind=="constant" and bins==1:
                assert len(seq)==23
                for i in range(1,24):
                    subprocess.run(["h5diff","-q",root/f"ck/ck_{i:09d}.h5",
                                    directory/f"trial-{i}.h5"],check=True)
            assert len(cost)==len(seq) and len(data)==69
            assert all(x["method"]==kind and int(x["bins"])==bins for x in data+checks)
            assert all(x["mode"]=="trbdf2" for x in seq) and len(checks)==2*len(seq)
            escape.extend(data)
            stages.extend(checks)
            steps.extend(dict(**tag,**x) for x in seq)
            costs.extend(dict(**tag,**x) for x in cost)
            for i,time in enumerate(times,1):
                a,b,c=[x for x in data if int(x["goal"])==i]
                assert [int(x["parts"]) for x in (a,b,c)]==[1,4,16]
                assert all(float(time[key])==float(a[key]) for key in ("time_s","time_lo_s"))
                raw=float(a["raw_erg"])
                assert raw>0
                lab=float(a["surface_erg"])/raw
                ray=float(a["ray_erg"])/raw
                lo,hi=[float(a[key])/raw for key in ("envelope_lo","envelope_hi")]
                native,mid,fine=[(float(x["causal_lo"])+float(x["causal_hi"]))/(2*raw) for x in (a,b,c)]
                rounding=64*math.ulp(1.)
                assert lo-rounding<=native<=hi+rounding
                signals.append(dict(**tag,goal=i,step=a["step"],crossings=a["crossings"],
                    lab=lab,ray=ray,native=native,parts4=mid,parts16=fine,
                    envelope_lo=lo,envelope_hi=hi,transport=ray-native,
                    flux_difference=lab-ray,angular_difference=native-fine))
            def peak(key):
                return max(abs(float(x[key])/float(x["raw_erg"])) for x in data)
            def count(key):
                return sum(int(x[key]) for x in seq)
            summaries.append(dict(**tag,steps=len(seq),newton=count("accepted_newton"),
                rejected_newton=count("rejected_newton"),rejected_error=count("rejected_error"),
                gmres=count("gmres"),transfers=count("transfers"),
                max_history_error=max(float(x["history_error"]) for x in checks),
                min_I=min(float(x["min_I"]) for x in checks),
                min_old=min(float(x["low_history"]) for x in checks),
                max_depth=max(float(x["max_depth"]) for x in checks),
                peak_residual=peak("residual_erg"),peak_gap=peak("gap_erg"),
                peak_storage_difference=max(abs(float(x["stored_erg"])-float(x["angular_erg"]))
                                            /float(x["raw_erg"]) for x in data),
                **{key:a[key] for key in ("time_s","T","rho","xH2","h2_erg","raw_erg","surface_erg")}))
    gas=list(compare(trial,signals))
    pinned_provenance(root,pin,range(24))
    out.mkdir()
    for name,records in (("times",times),("switch",pulses),("summary",summaries),
                         ("signal",signals),("escape",escape),("stages",stages),
                         ("gas",gas),("sequence",steps),("cost",costs)):
        save(out/f"{name}.csv",records)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise RuntimeError("Expected RUN PIN TRIAL NEW_OUT with assertions")
    with localcontext() as ctx:
        ctx.prec=80
        collect(*map(Path,sys.argv[1:]))
