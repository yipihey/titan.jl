"""Audit free-step subdivisions from one origin through multiple recorded clocks.

Run with PYTHONPATH=test:scripts. Arguments are SLICE OUTPUT START STOP BINS...
The surface and shock faces are shell numbers, one less than Julia face indices.
"""
import contextlib
import csv
import io
import math
from pathlib import Path
import subprocess
import sys

from abn02_compare import YEAR, M_SUN
from check_cloud_surface import check, rows
from check_native_cloud_lw import read, require
from cloud_prefix import clock_after, pinned_provenance
from compare_cloud_states import read as state, checkpoint_config
from native_collapse import verify_lines


def elapsed(start,stop):
    return math.fsum((stop[0],-start[0],stop[1],-start[1]))


def bracket(samples,origin):
    """Bracket a sampled flag without interpolating a jump across grid faces."""
    previous = None
    for s in samples:
        time = elapsed(origin,(s["time_s"],s["time_lo_s"]))
        if s["edge"]:
            return previous,time
        previous = time
    return previous,None


def schedule(steps,start,count,anchors,*,control=True,final_only=False):
    """Match solver proposals to all targets, including multi-step subdivisions."""
    n = start
    for ref,(left,right,dt) in anchors.items():
        if final_only:
            require(count==1 and not control and len(anchors)==1,"Expected a single target")
        else:
            require(clock_after(left,dt)==right,"Reference is not a free step")
        t = left
        for i in range(1,count+1):
            goal = right if final_only else clock_after(left,dt*(i/count))
            require(t<goal,"Unresolvable target")
            while t<goal:
                r = next(steps,None)
                n += 1
                require(r and (r["step"],r["ref"],r["bin"])==(n,ref,i),"Missing or misplaced step")
                end = r["time_s"],r["time_lo_s"]
                duration = r["dt_s"]
                require(t<end<=goal and clock_after(t,duration)==end,"Incorrect solver clock")
                require(0<duration<=min(r["proposal"],r["cap"]),"Step exceeds proposal or cap")
                if count==1 and control:
                    require(n==ref and duration==dt and math.isinf(r["cap"]),"Control changed")
                else:
                    # The solver uses the smaller of the cap and proposal.
                    # Any target can be several proposals away. Its distance
                    # rounded to a single Float64 can overshoot the clock.
                    allowed=min(r["cap"],r["proposal"])
                    require(math.isfinite(r["cap"]) and clock_after(t,allowed)<=goal,
                            "Cap overshoots target")
                yield ref,r,end==right
                t = end
    require(next(steps,None) is None,"Unexpected step after target")


def solution(root,trial,start,stop,count,*,control=True,final_only=False,replay=None):
    pin=root/"pin"
    pinned_provenance(root,pin/"prefix.sha256",range(start,stop+1))
    keys=("time_s","time_lo_s","dt_s","newton","gmres","error_estimate","rejected_error","rejected_newton")
    refs={int(r["step"]):{k:float(r[k]) for k in keys}
          for r in read(pin/"solver.csv") if (final_only or r["mode"]=="trbdf2") and start<int(r["step"])<=stop}
    if replay is not None:
        require(not control and not final_only,"Use a refined trial for adaptive clocks")
        end,=solution(root,replay,start,stop,1,control=False,final_only=True)
        stop=end["step"]
        refs={int(r["step"]):r for r in rows(replay/"steps.csv")}
    ledger=pin if replay is None else replay
    surface_faces={int(r["step"]):int(r["j_surface"])-1 for r in rows(ledger/"diagnostics.csv")}
    return verify_window(root,trial,start,stop,count,refs,surface_faces,
                         control=control,final_only=final_only,replay=replay)


def verify_window(root,trial,start,stop,count,refs,surface_faces,*,control,final_only=False,replay=None):
    """Audit a trial after the caller has authenticated the reference checkpoints and ledger."""
    if not __debug__:
        raise RuntimeError("Enable assertions for check_cloud_surface")
    base,origin,initial=state(root/f"ck/ck_{start:09d}.h5",precise=True)
    cfg=checkpoint_config(base)
    anchors={}
    left=origin
    for n in range(start+1,stop+1):
        r=refs[n]
        right=(r["time_s"],r["time_lo_s"])
        anchors[n]=(left,right,r["dt_s"])
        left=right
    if final_only:
        anchors={stop:(origin,left,elapsed(origin,left))}
    with contextlib.redirect_stdout(io.StringIO()):
        check(trial,trial/"diagnostics.csv")
    samples=list(rows(trial/"surface.csv"))
    # A control can start after formation. Match its pinned surface, including
    # the zero sentinel on pre-formation slices.
    require(samples[0]["step"]==start and
            (not control or samples[0]["edge"]==surface_faces.get(start,0)),
            "Unexpected initial state")
    faces=iter(rows(trial/"faces.csv"))
    fixed=next(surface_faces[i] for i in anchors if surface_faces[i])
    def check_sample(s,step,t,q):
        require((s["step"],s["time_s"],s["time_lo_s"])==(step,*t),"Surface clock disagrees")
        require((s["rho"],s["T"],s["xH2"])==(q["rho"][0],q["T"][0],q["x_chem_2"][0]),
                "Wrong central sample")
        for k in range(1,face_count+1):
            f=next(faces,None)
            require(f and f["face"]==k and f["step"]==step and f["mass_sun"]==q["m"][k]/M_SUN and
                    f["radius_cm"]==q["r"][k] and f["u_cm_s"]==q["u"][k] and
                    f["rho"]==q["rho"][k-1] and f["xH2"]==q["x_chem_2"][k-1],
                    "Face disagrees with checkpoint")
    face_count=sum(r["step"]==start for r in rows(trial/"faces.csv"))
    require(face_count>=fixed,"Missing control surface face")
    check_sample(samples[0],start,origin,initial)
    energies=rows(trial/"conservation.csv")
    stages=iter(read(trial/"lines.csv"))
    data=schedule(rows(trial/"steps.csv"),start,count,anchors,control=control,final_only=final_only)
    result=[]
    first,last=bracket(samples,origin)
    prior=initial
    totals=[]
    for (ref,r,aligned),s,e in zip(data,samples[1:],energies,strict=True):
        step=int(r["step"])
        file=trial/f"step-{step}.h5"
        config,clock,q=state(file,precise=True)
        require(base==config and initial["r"]==q["r"] and clock==(r["time_s"],r["time_lo_s"]),
                "Changed configuration, mesh or time")
        check_sample(s,step,clock,q)
        require(e["step"]==step and e["dE_tot"]+e["flux_work"]-e["src_net"]==e["imbalance"],
                "Incorrect energy ledger")
        pair=[next(stages),next(stages)]
        require([(int(x["step"]),x["stage"]) for x in pair]==[(step,"midpoint"),(step,"endpoint")],
                "Wrong line stages")
        defect=verify_lines(pair,e,r["dt_s"],cfg["solver"]["h2_coupling_tol"])
        if count==1 and control:
            subprocess.run(["h5diff","-q",root/f"ck/ck_{ref:09d}.h5",file],check=True)
            orig=refs[ref]
            require(all(orig[k]==r[k] for k in ("newton","gmres","error_estimate")) and
                    orig["rejected_error"]+orig["rejected_newton"]==r["retries"],
                    "Solver decisions differ")
        totals.append((r,e,defect))
        if aligned:
            saved=root/f"ck/ck_{ref:09d}.h5" if replay is None else replay/f"step-{ref}.h5"
            _,stamp,reference=state(saved,precise=True)
            require(clock==stamp,"Missed reference time")
            def difference(key,relative=False):
                return max(abs(a-b)/(abs(b) if relative else 1)
                           for a,b in zip(q[key],reference[key],strict=True))
            mass=q["m"][fixed]/M_SUN
            duration=anchors[ref][2]
            result.append(dict(bins=count,reference=ref,step=step,elapsed_s=elapsed(origin,clock),
                last_unflagged_s=first,first_flagged_s=last,T=s["T"],rho=s["rho"],xH2=s["xH2"],
                core=s["core"],edge=s["edge"],shock=s["shock"],selected_msun=s["M_surface"],
                fixed_face=fixed,fixed_msun=mass,
                inflow_msun_yr=(q["m"][fixed]-prior["m"][fixed])/M_SUN*YEAR/duration,
                force_over_g=s["max_force_rel"],peak_acc_over_g=s["max_acc_rel"],
                max_dT_K=difference("T"),max_drho_rel=difference("rho",True),
                max_dxH2=difference("x_chem_2"),max_du_cm_s=difference("u"),
                accepted=len(totals),retries=sum(int(x["retries"]) for x,_,_ in totals),
                gmres=sum(int(x["gmres"]) for x,_,_ in totals),max_dt_s=max(x["dt_s"] for x,_,_ in totals),
                escaped_erg=math.fsum(x["h2_escaped_erg"] for _,x,_ in totals),
                flux_work=math.fsum(x["flux_work"] for _,x,_ in totals),
                abs_imbalance=math.fsum(abs(x["imbalance"]) for _,x,_ in totals),
                max_coupling=max(v for _,_,v in totals)))
            totals.clear()
            prior=q
    require(next(stages,None) is None and next(faces,None) is None,"Trailing rows")
    return result


if __name__=="__main__":
    root,out=map(Path,sys.argv[1:3])
    start,stop,*counts=map(int,sys.argv[3:])
    data=[r for count in counts for r in solution(root,out/f"bins-{count}",start,stop,count)]
    writer=csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
