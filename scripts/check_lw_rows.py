"""Audit the LW energy and flux rows of an exact, fixed-grid TR-BDF2 replay.

Call after compare_projection_window.py. Require all checkpoint datasets
and the gas decisions to match the previous experiment. Only the last
accepted material check in each stage contributes to the energy ledger.
"""
from collections import defaultdict, deque
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from cloud_retry_cost import C2, GAMMA, flag
from compare_cloud_states import read
from compare_projection_window import records, save

C = 2.99792458e10
B = (1-GAMMA)**2/(GAMMA*(2-GAMMA))


def terms(r):
    """Powers in erg/s. Positive flux divergence and absorption drain the group."""
    v,m,dt = r["volume"],r["mass"],r["dt"]
    storage = (r["E"]*v-r["old_erg"])/dt
    flux = r["outer"]-r["inner"]
    absorption = C*r["opacity"]*r["stage_E"]*m
    emission = r["emissivity"]*m
    line = r["line_source"]*v
    # Residual remainder includes advective transport, pressure work,
    # the bin-edge term and rounding. Do not interpret as a measured source.
    rest = math.fsum([r["energy"],-storage,-flux,-absorption,emission,line])
    acoustic = abs(r["energy"])*dt/(m*r["cs"]**2)
    return dict(storage=storage,divergence=flux,absorption=absorption,
                emission=emission,line=line,remainder=rest,acoustic=acoustic)


def check_stage(raw,previous,current,mid,dt,theta):
    n=len(previous["E_3"])
    if len(raw)!=n or current["r"]!=previous["r"] or len(current["r"])!=n+1:
        raise ValueError("Wrong mesh")
    rows=[{k:float(v) for k,v in r.items()} for r in raw]
    for i,r in enumerate(rows):
        last=i+1==n
        if not all(math.isfinite(v) for k,v in r.items() if not (last and k in ("tie","tau"))):
            raise ValueError("Nonfinite stage")
        if (r["k"]!=i+1 or r["dt"]!=dt or r["theta"]!=theta
                or min(r["cs"],r["mass"],r["volume"])<=0 or min(r["E"],r["stage_E"])<0):
            raise ValueError("Invalid row")
        a,b=current["r"][i:i+2]
        volume=(4*math.pi/3)*(b-a)*(b*b+b*a+a*a)
        if volume!=r["volume"] or 4*math.pi*b*b!=r["area"]:
            raise ValueError("Incorrect geometry")
        E0=previous["E_3"][i]
        history=E0*volume
        if mid is not None:
            Eg=mid[i]["E"]*volume
            history=Eg+B*(Eg-history)
            if current["E_3"][i]!=r["E"] or current["F_3"][i+1]!=r["flux"]:
                raise ValueError("Wrong endpoint")
        if (history!=r["old_erg"] or r["stage_E"]!=theta*r["E"]+(1-theta)*E0
                or r["stage_F"]!=theta*r["flux"]+(1-theta)*previous["F_3"][i+1]):
            raise ValueError("Incorrect conserved history or stage interpolation")
        if r["outer"]!=r["area"]*r["stage_F"] or r["inner"]!=(rows[i-1]["outer"] if i else 0.):
            raise ValueError("Inconsistent face powers")
        r.update(terms(r))
        if last:
            if not math.isnan(r["tie"]) or not math.isnan(r["tau"]):
                raise ValueError("Incorrect boundary row")
        else:
            if not (0<=r["tie"]<=1 and r["tau"]>=0):
                raise ValueError("Invalid flux interpolation")
            if r["tie"]==1:
                # At 54.5 K the LW bath dipole underflows to zero.
                donor=r if r["h"]>=0 else rows[i+1]
                target=r["h"]*donor["stage_E"]
                defect=r["stage_F"]/C-target
                if r["area"]*defect!=r["momentum"]:
                    raise ValueError("Wrong thin flux residual")
                r.update(target=target,defect=defect)
    return rows


def frozen_transport(rows):
    """Solve the frozen thin-face equations for the stage energy.

    Use the original power at boundaries and partially tied faces. Hold
    angular ratios, emissivities, mechanical transport and gas fixed. Each
    strictly upwind face creates a single directed edge on a line. The
    graph is acyclic even if h changes sign, so donor substitution suffices.
    This is a diagnostic. No positivity projection or state update is made.
    """
    n=len(rows)
    outgoing=[[] for _ in rows]
    incoming=[[] for _ in rows]
    pending=[0]*n
    diagonal=[]
    rhs=[]
    for i,r in enumerate(rows):
        d=r["volume"]/(r["theta"]*r["dt"])+C*r["mass"]*r["opacity"]
        if not 0<d<math.inf:
            raise ValueError("Nonpositive storage plus absorption coefficient")
        diagonal.append(d)
        # Undo only the original tied face powers below. Retaining the
        # measured residual keeps the remaining terms at their actual values.
        rhs.append([d*r["stage_E"],-r["energy"]])
    for i,r in enumerate(rows[:-1]):
        if r["tie"]!=1:
            continue
        rhs[i].append(r["outer"])
        rhs[i+1].append(-r["outer"])
        h=r["h"]
        if not h:
            continue
        source,dest=(i,i+1) if h>0 else (i+1,i)
        outgoing[source].append((dest,abs(h)*r["area"]*C))
        pending[dest]+=1
    ready=deque(i for i,m in enumerate(pending) if not m)
    while ready:
        i=ready.popleft()
        r=rows[i]
        coefficient=math.fsum([diagonal[i],*(a for _,a in outgoing[i])])
        energy=math.fsum(rhs[i]+incoming[i])/coefficient
        if not math.isfinite(energy):
            raise ValueError("Invalid frozen solution")
        r["frozen_stage"]=energy
        r["frozen_end"]=math.fsum([energy,r["theta"]*r["E"],-r["stage_E"]])/r["theta"]
        for j,a in outgoing[i]:
            incoming[j].append(a*energy)
            pending[j]-=1
            if not pending[j]:
                ready.append(j)
    if any(pending):
        raise ValueError("Cyclic upwind graph")
    # Reassemble with signed face powers in spatial order and test the
    # componentwise backward error against floating point roundoff.
    delta=[0.]
    for i,r in enumerate(rows[:-1]):
        donor=rows[i if r["h"]>=0 else i+1]
        change=r["area"]*(C*r["h"]*donor["frozen_stage"])-r["outer"] if r["tie"]==1 else 0.
        delta.append(change)
    delta.append(0.)
    for i,r in enumerate(rows):
        v=[r["energy"],diagonal[i]*r["frozen_stage"],-diagonal[i]*r["stage_E"],
           delta[i+1],-delta[i]]
        scale=math.fsum(map(abs,v))+abs(r["outer"])+abs(r["inner"])
        r["backward"]=abs(math.fsum(v))/scale if scale else 0.
        # Fewer than 16 rounded operations along one row, including the
        # two distinct product orders used to assemble the face powers.
        if not r["backward"]<=16*sys.float_info.epsilon:
            raise ValueError("Inconsistent frozen balance")


def summarize(step,theta,rows):
    i=max(range(len(rows)),key=lambda j:rows[j]["E"])
    peak=rows[i]
    thin=[r for r in rows if "defect" in r]
    edge=max(thin,key=lambda r:abs(r["defect"])) if thin else None
    def total(key):
        return math.fsum(abs(r[key]) for r in rows)
    return dict(step=step,theta=theta,solve=int(peak["solve"]),dt=peak["dt"],
                peak_shell=i+1,peak=peak["E"],thin=len(thin),
                worst_face=int(edge["k"])+1 if edge else None,
                flux_gap=abs(edge["defect"]) if edge else None,
                abs_absorption=total("absorption"),abs_emission=total("emission"),
                abs_line=total("line"),abs_storage=total("storage"),
                abs_divergence=total("divergence"),abs_remainder=total("remainder"),
                abs_residual=total("energy"),peak_acoustic=max(r["acoustic"] for r in rows),
                negative_history=sum(r["old_erg"]<0 for r in rows),
                frozen_at_peak=peak["frozen_end"],frozen_max=max(r["frozen_end"] for r in rows),
                frozen_min=min(r["frozen_end"] for r in rows),
                negative_stage=sum(r["frozen_stage"]<0 for r in rows),
                negative_end=sum(r["frozen_end"]<0 for r in rows),
                backward=max(r["backward"] for r in rows))


def audit(root,base,trial,out):
    cfg=tomllib.loads((root/"config.toml").read_text())
    rad=cfg["radiation"]
    if not (cfg["mesh"]["mode"]=="eulerian" and rad["t_cmb"]==54.5 and
            rad["edges_ev"][1]<12.4<rad["edges_ev"][2] and rad["ngroups"]==6):
        raise ValueError("Wrong band or setup")
    for name in ("material","held"):
        if (trial/f"{name}.csv").read_bytes()!=(base/f"{name}.csv").read_bytes():
            raise ValueError("Material decisions changed")
    decisions=defaultdict(list)
    groups=defaultdict(list)
    for r in records(trial/"material.csv"):
        decisions[int(r["step"]),float(r["theta"])].append(r)
    for r in records(trial/"lw.csv"):
        groups[int(r["step"]),int(r["solve"])].append(r)
    log=list(records(trial/"sequence.csv"))
    start=int(log[0]["step"])-1
    conf,_,before=read(root/"ck"/f"ck_{start:09d}.h5",precise=True)
    summaries=[]
    peaks=[]
    for k,s in enumerate(log,start+1):
        path=f"trial-{k}.h5"
        subprocess.run(["h5diff","-q",base/path,trial/path],check=True)
        other,clock,after=read(trial/path,precise=True)
        if (other!=conf or int(s["step"])!=k or clock!=(float(s["time_s"]),float(s["time_lo_s"]))
                or s["mode"]!="trbdf2" or int(s["rejected_newton"])+int(s["rejected_error"])):
            raise ValueError("Expected a clean exact replay")
        mid=None
        for theta,factor in ((.5,GAMMA),(1.,C2)):
            checks=decisions.pop((k,theta))
            for j,check in enumerate(checks,1):
                raw=groups.pop((k,int(check["solve"])))
                if flag(check,"repeat_solve")!=(j<len(checks)) or len(raw)!=len(after["E_3"]):
                    raise ValueError("Wrong material exit")
            rows=check_stage(raw,before,after,mid,float(s["dt_s"])*factor,theta)
            frozen_transport(rows)
            item=summarize(k,theta,rows)
            summaries.append(item)
            p=item["peak_shell"]
            # Keep both bounding faces of the peak in the compact record.
            for index in range(max(0,p-2),min(len(rows),p+1)):
                peaks.append(dict(rows[index],target=rows[index].get("target"),defect=rows[index].get("defect")))
            mid=rows
        before=after
    if decisions or groups:
        raise ValueError("Unused decisions or rows")
    out.mkdir()
    save(out/"stages.csv",summaries)
    save(out/"peaks.csv",peaks)


if __name__=="__main__":
    if len(sys.argv)!=5:
        raise SystemExit("Expected RUN BASELINE TRIAL OUTPUT")
    audit(*map(Path,sys.argv[1:]))
