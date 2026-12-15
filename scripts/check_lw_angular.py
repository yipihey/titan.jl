"""Check recorded atomic rates and integrate fixed-shell sources on independent rays.

No light enters the LW band at the cloud boundary in this experiment.
Use ordered snapshots matching cloud_lw_angular.jl. The first snapshot
is also checked against the detailed stage ledger at the endpoint.
"""
from itertools import groupby
import math
from pathlib import Path
import sys

from check_lw_rows import C, frozen_transport
from cloud_prefix import pinned_provenance
from compare_cloud_states import read
from compare_projection_window import records, save


def quadrature(panels):
    """Composite four point Gauss-Legendre on (0,1)."""
    if panels<1:
        raise ValueError("Positive panel count required")
    for i in range(panels):
        for s in (-1,1):
            x=math.sqrt((3+s*2*math.sqrt(6/5))/7)
            w=(18-s*math.sqrt(30))/36
            for sign in (-1,1):
                yield (i+(1+sign*x)/2)/panels,w/(2*panels)


def chord(r2,chi,source,i,j,t):
    """Inward intensity and outward minus inward at interface i.

    The tangent falls inside shell j. Parameterize each interval in
    squared impact parameter to remove the square-root endpoint at grazing
    incidence. r2 contains squared outer radii starting with the first shell.
    """
    lo=r2[j-1] if j else 0.
    span=r2[j]-lo
    p2=lo+span*(1-t)*(1+t)
    z=math.sqrt(span)*t
    mu=math.sqrt(((r2[i]-r2[j])+z*z)/r2[i])
    jac=span*t/(r2[i]*mu)
    layers=[-math.expm1(-chi[j]*z)]
    for k in range(j+1,len(r2)):
        next_z=math.sqrt(r2[k]-p2)
        length=(r2[k]-r2[k-1])/(next_z+z)
        layers.append(-math.expm1(-chi[k]*length))
        z=next_z
    incident=0.
    for k in range(len(r2)-1,i,-1):
        incident+=layers[k-j]*(source[k]-incident)
    # Propagate the difference to avoid subtracting nearly equal intensities.
    diff=0.
    for order in (range(i,j-1,-1),range(j,i+1)):
        for k in order:
            diff+=layers[k-j]*((source[k]-incident)-diff)
    return mu,jac,incident,diff


def ratio(r,chi,source,i,panels):
    """H/J on the outer face of zero-based shell i."""
    r2=[x*x for x in r]
    h,j=[],[]
    nodes=list(quadrature(panels))
    for k in range(i+1):
        for t,w in nodes:
            mu,jac,incident,diff=chord(r2,chi,source,i,k,t)
            h.append(w*jac*mu*diff)
            j.append(w*jac*(2*incident+diff))
    return math.fsum(h)/math.fsum(j)


def inspect(group,state):
    rows=[{k:float(v) for k,v in r.items()} for r in group]
    if len(rows)!=len(state["E_3"]):
        raise ValueError("Missing shells")
    for i,r in enumerate(rows):
        if (not all(math.isfinite(v) for v in r.values()) or int(r["k"])!=i+1 or
                r["E"]!=state["E_3"][i] or r["F"]!=state["F_3"][i+1] or
                r["r"]!=state["r"][i+1] or r["T"]!=state["T"][i] or r["rho"]!=state["rho"][i]):
            raise ValueError("Different cloud state")
        for mode in ("","changed_"):
            if (min(r[mode+"chi"],r[mode+"source"])<=0 or abs(r[mode+"h"])>1 or
                    not 0<=r[mode+"f"]<=1):
                raise ValueError("Invalid moments or extinction")
        if ((r["ind"]+r["rev"])/(C*r["E"])!=r["absorption"] or
                r["chi"]+r["absorption"]!=r["changed_chi"]):
            raise ValueError("Inconsistent removal term")
        gross=[r["sp"],-r["ind"],r["two"],-r["rev"]]
        scale=math.fsum(map(abs,gross))
        diff=abs(math.fsum([*gross,-r["net"]]))
        r["split_error"]=diff/scale if scale else diff
        # Reconstruct the old denominator from its source function.
        extinction=(r["scatter"]+r["continuum"])/(4*math.pi*r["source"])
        source=(r["scatter"]+r["continuum"]+r["sp"]+r["two"])/(4*math.pi*(extinction+r["absorption"]))
        r["source_error"]=abs(source/r["changed_source"]-1)
    return rows


def flux_scaling(state,i,defect):
    # Evaluate the solver's nominal flux weighting on the saved state.
    # At a pure endpoint tie the local flux column of the raw Jacobian
    # is A*s_F/c. Other columns can increase the row maximum.
    means=[(state[f"E_{g}"][i]+state[f"E_{g}"][i+1])/2 for g in range(1,7)]
    total=0.
    for value in means:
        total+=value
    flux=abs(state["F_3"][i+1])
    local=max(C*means[2],flux)
    column=max(flux,C*max(means[2],1e-12*total,1e-35))
    weight=local/max(local,1e-10*C*max(total,1e-30))
    return dict(energy_sum=total,column=column,weight=weight,
                relative_to_local=C*abs(defect)/local,
                scaled_by_column=C*abs(defect)*weight/column)


def angular(rows):
    r=[x["r"] for x in rows]
    peak=max(range(len(rows)),key=lambda k:rows[k]["E"])
    jump=max(range(len(rows)-1),key=lambda k:abs(rows[k]["h"]-rows[k]["changed_h"]))
    for name,i in (("peak",peak),("largest_shift",jump)):
        for mode in ("","changed_"):
            opacity=[x[mode+"chi"] for x in rows]
            source=[x[mode+"source"] for x in rows]
            estimates=[ratio(r,opacity,source,i,n) for n in (1,2,4,8)]
            yield dict(site=name,face=i+2,case="atomic" if mode else "original",
                       titan=rows[i][mode+"h"],gauss4=estimates[0],gauss8=estimates[1],
                       gauss16=estimates[2],gauss32=estimates[3])


def audit(root,pin,ledger,table,out,paths):
    steps=[int(k) for k in paths if k.isdecimal()]
    pinned_provenance(root,pin,steps)
    groups=groupby(records(table),lambda r:int(r["label"]))
    checks=[]
    rays=[]
    first=None
    for n,(path,(label,g)) in enumerate(zip(paths,groups,strict=True),1):
        direct=path.isdecimal()
        f=root/"ck"/f"ck_{int(path):09d}.h5" if direct else Path(path)
        cfg,clock,state=read(f,precise=True)
        rows=inspect(g,state)
        step=int(rows[0]["step"])
        if (n!=label or any(r["step"]!=step for r in rows) or (direct and step!=int(path))):
            raise ValueError("Incorrect sample")
        if n==1:
            first=(cfg,clock,rows,state)
        if first[0]!=cfg or (n==2 and clock!=first[1]):
            raise ValueError("Mismatched setup or paired times")
        identifier=dict(label=n,step=step,time_s=clock[0],time_lo_s=clock[1])
        checks.append(dict(**identifier,reversed=sum(r["h"]*r["changed_h"]<0 for r in rows[:-1]),
                  max_shift=max(abs(r["h"]-r["changed_h"]) for r in rows[:-1]),
                  negative_net=sum(r["net"]<0 for r in rows),
                  min_absorption=min(r["absorption"] for r in rows),
                  split_error=max(r["split_error"] for r in rows),source_error=max(r["source_error"] for r in rows)))
        rays.extend(dict(**identifier,**r) for r in angular(rows))
    sample=first[2]
    peak=max(range(len(sample)),key=lambda i:sample[i]["E"])
    raw=[{k:float(v) for k,v in x.items()} for x in records(ledger)
         if int(x["step"])==sample[0]["step"] and float(x["theta"])==1.]
    changes=[]
    for mode in ("","changed_"):
        rows=[]
        for x,r in zip(raw,sample,strict=True):
            if x["E"]!=r["E"] or x["h"]!=r["h"] or x["line_source"]!=r["net"]:
                raise ValueError("Wrong angular replay")
            rows.append(dict(x,h=r[mode+"h"]))
        frozen_transport(rows)
        a=rows[peak]
        if a["tie"]!=1 or a["h"]<0:
            raise ValueError("Expected a tied outgoing face at the peak")
        gap=a["stage_F"]/C-a["h"]*a["stage_E"]
        changes.append(dict(case="atomic" if mode else "original",shell=peak+1,
                            recorded=a["E"],frozen=a["frozen_end"],observed_power=a["outer"],
                            target_power=a["area"]*(C*a["h"]*a["stage_E"]),
                            **flux_scaling(first[3],peak,gap),
                            negative=sum(r["frozen_end"]<0 for r in rows)))
    out.mkdir()
    for name,values in (("checks",checks),("rays",rays),("frozen",changes)):
        save(out/f"{name}.csv",values)


if __name__=="__main__":
    if len(sys.argv)<8:
        raise SystemExit("Expected RUN PIN STAGE_CSV SHELLS_CSV OUT PAIRED_SNAPSHOT PAIRED_SNAPSHOT [STEP...]")
    audit(*map(Path,sys.argv[1:6]),sys.argv[6:])
