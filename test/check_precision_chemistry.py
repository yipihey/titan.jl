"""Local, fixed-grid pressure sensitivities for the Run 99 mass interval."""
from math import fsum, isfinite, log, pi, ulp
from pathlib import Path
from struct import pack, unpack
import sys

from check_hot_chemistry import neutral, read_states, verify_inventory, partition
from cloud_ledger_balance import rows
from cloud_prefix import pinned_provenance
from compare_cloud_forces import snapshot, through_radius
from compare_projection_window import records, save
from refinement_cost import stamp
from scvh_core import TABLES, pressure, table
from scvh_energy import evaluate

STEPS = (1308,1318,1327,1328,1330)
MODELS = ("omitted","oscillator","bound_min","bound_max")
N = 18


def inventory(case, r):
    # Check H nuclei including HD, He nuclei, and charge including D⁺.
    a = {k:float(v) for k,v in case.items() if k!="model"}
    assert all(map(isfinite,a.values()))
    assert min(a[k] for k in ("hp","h","m","mp","hm","he","hep","hepp","e"))>=0
    n = r["nH_tot"]
    for total,target in (
        (fsum((a["hp"],a["h"],2*a["m"],2*a["mp"],a["hm"],r["nHD"]/n)),1.),
        (fsum((a["he"],a["hep"],a["hepp"])),fsum((r["nHe"],r["nHep"],r["nHepp"]))/n),
        (fsum((a["hp"],a["mp"],-a["hm"],a["hep"],2*a["hepp"],r["nDp"]/n)),a["e"])):
        assert abs(total-target)<=8*ulp(target)
    assert a["err"]<=1e-11 and abs(a["energy_error"])<=1e-11 and abs(a["pressure_error"])<=1e-11
    return a


def support(step,s,raw,name,p,t,mp):
    baseline = through_radius(s,N)
    contributions = []
    for j in range(1,N+1):
        radius = s.state["r"][j]
        m1,m2 = s.mass[j-1:j+1]
        factor = 4*pi*radius**2/((m1+m2)/2)
        def total(i):
            left,right = s.state["w"][i:i+2]
            return raw[i]["pressure"]+(2/3)*0.5*raw[i]["rho"]*(left*left+right*right)
        # The explorer stores total (gas + turbulent) pressure acceleration as Float32.
        native = factor*(total(j-1)-total(j))
        assert unpack("f",pack("f",native))[0]==s.frame["mom_pressure"][j-1]
        delta = factor*fsum((p[j-1],-p[j],-raw[j-1]["pressure"],raw[j]["pressure"]))
        if j==1:
            first = s.frame["mom_net"][0]+delta
        # Include only the interior half mass at the core's outer face.
        contributions.append(radius*(m1+(m2 if j<N else 0.))/2*delta)
    shift = fsum(contributions)/baseline["gravity_magnitude_erg"]
    return dict(step=step,model=name,T_center=t,p_center=p[0],p_ratio=p[0]/raw[0]["pressure"],
                H_in_H2p=mp,first_net_cm_s2=first,pressure_moment=baseline["pressure"]+shift,
                shift=shift,net_moment=baseline["net"]+shift)


def report(root,lit,source,out):
    pinned_provenance(root,root/"pin/prefix.sha256",STEPS)
    anchor = 1308,stamp(next(rows(root/"pin/diagnostics.csv")),"time")
    tables = {col:[table(lit/"SCVH95"/name,col) for name in TABLES] for col in (4,6)}
    levels = read_states(lit)
    assert len(levels)==302
    species = iter(rows(source/"species.csv"))
    cases = iter(records(source/"cases.csv"))
    trace,forces = [],[]
    for step in STEPS:
        s = snapshot(root,step,anchor=anchor)
        assert len(s.mass)==101
        raw = [next(species) for _ in s.mass]
        models = {name:[] for name in MODELS}
        alt = []
        for i,r in enumerate(raw):
            key = step,i+1
            assert (r["step"],r["k"])==key
            check = verify_inventory(s.state,i,r)
            if i>N:
                continue
            q = neutral(r,levels,levels)
            assert abs(log(partition(r["T"],levels))-r["lnZH2"])<=64*ulp(r["lnZH2"])
            trace.append(dict(step=step,k=i+1,**check,**{k:q[k] for k in
                ("T","rho","H2","neutral_eq","neutral_s","h2p_log_ratio")}))
            for name in MODELS:
                row = next(cases)
                assert (int(row["step"]),int(row["k"]),row["model"])==(*key,name)
                models[name].append(inventory(row,r))
            v = evaluate(dict(r,p=r["pressure"],u=r["energy"]),tables,*key)
            v["fixed_T"] = pressure(tables[4],v["X"],v["T"],v["rho"],v["p"],2)
            alt.append(v)
        forces.append(support(step,s,raw,"native",[a["pressure"] for a in raw],raw[0]["T"],""))
        for name,block in models.items():
            forces.append(support(step,s,raw,name,[a["p"] for a in block],block[0]["T"],2*block[0]["mp"]))
        for name,t in (("linear","T_linear"),("cubic","T_cubic"),("fixed_T","T")):
            forces.append(support(step,s,raw,"scvh_"+name,[a[name] for a in alt],alt[0][t],""))
    assert next(species,None) is next(cases,None) is None
    save(out/"trace.csv",trace)
    save(out/"forces.csv",forces)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected MASS TABLES EXTRACT NEW_OUTPUT_DIRECTORY with assertions enabled")
    report(*map(Path,sys.argv[1:]))
