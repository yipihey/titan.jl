"""Match native shock replays at one recorded clock. Run with PYTHONPATH=test:scripts."""
from math import fsum, isfinite
from pathlib import Path
import sys

from central_h2_budget import B, C2, GAMMA
from check_native_surface_window import solution, require, rows
from check_radiation_trace import integrated_budget, NG
from cloud_curvature import curvature
from cloud_prefix import curvature as check_curvature
from compare_cloud_states import checkpoint_config, compare, read
from compare_projection_window import save


def radiation(trial, shell, initial, *, check_inner_hp=True):
    """Rebuild all ledger columns from both stage powers and the endpoint."""
    config,_,before = read(initial,precise=True)
    rtol = checkpoint_config(config)["solver"]["dterr_rtol"]
    powers = rows(trial/"powers.csv")
    for step, recorded in zip(rows(trial/"steps.csv"),rows(trial/"radiation_budget.csv"),strict=True):
        n, dt = int(step["step"]),step["dt_s"]
        _,_,state = read(trial/f"step-{n}.h5",precise=True)
        cfg,_,mid = read(trial/f"tr-only-{n}.h5",precise=True)
        require(cfg==config and mid["r"]==state["r"],"Changed TR mesh or inputs")
        pairs = []
        for k in range(1,len(state["r"])):
            for g in range(1,NG+1):
                p = next(powers,None)
                require(p and (p["step"],p["shell"],p["group"])==(n,k,g),
                        "Missing or misordered stage power")
                pair = dt*GAMMA*(1+B)*p["tr_erg_s"],dt*C2*p["bdf_erg_s"]
                require(all(map(isfinite,pair)),"Nonfinite radiation residual")
                pairs.append(pair)
        calculated = dict(step=n,dt_s=dt,**integrated_budget(state,pairs))
        require(calculated==recorded,"Radiation budget differs from accepted stages")
        tr,bdf = pairs[(shell-1)*NG+1]
        # Compare the unweighted H+ and H2 indicators on both sides of the
        # same face with the actual controller maximum over all terms.
        estimates = {}
        for side,k in (("inner",shell-1),("outer",shell)):
            for species,key in (("Hp","x_chem_1"),("H2","x_chem_2")):
                values = [s[key][k] for s in (before,mid,state)]
                require(all(0<=v<=1 for v in values),"Invalid abundance")
                estimates[f"{side}_{species}"] = curvature(values,rtol,0.05)
                if check_inner_hp and side=="inner" and species=="Hp":
                    # Test the specific Run 103 hypothesis against the solver
                    # value, allowing for different libm log implementations.
                    check_curvature(dict(family="x",weight=1,scale=0.05,rtol=rtol,
                                         value=step["error_estimate"],before=values[0],
                                         mid=values[1],after=values[2]))
        yield dict(**calculated,optical_tr_erg=tr,optical_bdf_erg=bdf,
                   controller=step["error_estimate"],**estimates,
                   fluxes=[s["F_1"] for s in (before,mid,state)])
        before = state
    require(next(powers,None) is None,"Extra stage powers")


def audit(source, window, ref, counts, out):
    original, = rows(source/"pin/radiation_budget.csv")
    shell = int(original["shell"])
    require(original["step"]==ref and original["group"]==2,"Expected one optical peak")
    require(counts==sorted(set(counts)) and counts[0]==1 and len(counts)>1,"Expected increasing bins")
    endpoints, totals, stages, samples = {},[],[],[]
    for count in counts:
        trial = window/f"bins-{count}"
        result, = solution(source,trial,ref-1,ref,count)
        require(result["shock"]==shell==result["edge"]+1,"Shock moved relative to peak")
        if count==1:
            for file in ("radiation_budget.csv","conservation.csv"):
                pinned, = rows(source/"pin"/file)
                actual, = rows(trial/file)
                require(all(pinned[key]==val for key,val in actual.items()),"Changed "+file)
        data = list(radiation(trial,shell,source/f"ck/ck_{ref-1:09d}.h5"))
        stages.extend(dict(bins=count,**r) for r in data)
        peak = max(data,key=lambda r:r["relative"])
        totals.append(dict(**result,peak_ratio=peak["relative"],peak_shell=int(peak["shell"]),
                           peak_group=int(peak["group"]),signed_erg=fsum(r["signed_erg"] for r in data),
                           absolute_erg=fsum(r["absolute_erg"] for r in data)))
        endpoints[count] = trial/f"step-{result['step']}.h5"
        _,_,q = read(endpoints[count],precise=True)
        for k in range(shell-2,shell+1):
            samples.append(dict(bins=count,shell=k+1,T=q["T"][k],rho=q["rho"][k],
                                xHp=q["x_chem_1"][k],xH2=q["x_chem_2"][k],
                                ir=q["E_1"][k],optical=q["E_2"][k],
                                ir_flux=q["F_1"][k+1],optical_flux=q["F_2"][k+1]))
    fields = {"T","rho","u","x_chem_1","x_chem_2","E_1","E_2","F_1","F_2"}
    changes = []
    for a,b in dict.fromkeys([*zip(counts,counts[1:]),(1,counts[-1])]):
        # Use the finer profile as denominator. compare includes the low words.
        records = [r for r in compare(endpoints[b],endpoints[a]) if r["field"] in fields]
        require({r["field"] for r in records}==fields,"Incomplete endpoint profile")
        changes.extend(dict(coarse=a,fine=b,**r) for r in records)
    # Follow a single physical radius throughout. The checkpoint arrays
    # include the origin, so index 30 in the profile is outer face 29.
    full, = (r for r in changes if r["field"]=="F_1" and
             (r["coarse"],r["fine"])==(1,counts[-1]))
    face = full["max_abs_index"]-1
    for row in stages:
        before,mid,end = row.pop("fluxes")
        row.update(face=face,r_cm=q["r"][face],ir_flux_before=before[face],
                   ir_flux_tr=mid[face],ir_flux_end=end[face])
    out.mkdir()
    for name,records in (("totals",totals),("stages",stages),("shock",samples),("profiles",changes)):
        save(out/(name+".csv"),records)


if __name__=="__main__":
    source, window, out = map(Path,sys.argv[1:4])
    audit(source,window,int(sys.argv[4]),list(map(int,sys.argv[5:])),out)
