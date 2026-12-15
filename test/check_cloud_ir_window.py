"""Audit one coupled infrared experiment. The ordinary run is read-only."""
from decimal import localcontext
import argparse
import hashlib
import math
from pathlib import Path
import struct
import subprocess
import sys

from check_radiation_trace import rows, save
from cloud_ir_chords import stages
from cloud_ir_link import check_stage
from cloud_prefix import attributes, clock_after, pinned_provenance
from cloud_ray_balance import ray_grid, history, energy_pairs
from cloud_retry_cost import GAMMA, C2
from compare_cloud_states import read


def dataset_digest(path):
    """Pin all attributes and datasets, independent of HDF5 file creation times."""
    # The first line of h5dump contains the machine-specific path.
    dump=subprocess.check_output(["h5dump","-y","-m","%.17g",path])
    return hashlib.sha256(dump.split(b"\n",1)[1]).digest()


def verify_distributed_parent(path,step):
    expected={
        595:"d8c88543f28596479d8b548462e4d9f988bcc2452ba99ee6915ab158ac047dc4",
        612:"c6d79a772a90de0ba929b73da1c10a1e8c19fb8057dd8a9e930d6001287b6d29",
    }
    assert dataset_digest(path).hex()==expected[step]


def midpoint_reference(previous,folder,key):
    """Invert the BDF history extrapolation for the TR endpoint.

    Work in excess units. This linear combination can be signed even
    when the accepted states and their TR endpoint are positive.
    """
    n=len(previous[0])
    packed=struct.unpack(f"={4*n}d",(folder/f"old-{key}.bin").read_bytes())
    b=(1-GAMMA)**2/(GAMMA*(2-GAMMA))
    result=[]
    for j in range(2*n):
        col,i=divmod(j,n)
        old=math.fsum([float(previous[col][i]),float(previous[col+2][i])])
        extrapolated=math.fsum([packed[j],packed[j+2*n]])
        result.append(math.fsum([extrapolated,b*old])/(1+b))
    return result[:n],result[n:],[0.]*n,[0.]*n


def verify(root,manifest,folder,step,start_step,*,control=False,parent=None,proposal=False,kind="constant"):
    assert not proposal or parent is not None
    pins = sorted({0,*range(start_step,step+1)}) if parent is None else [0,step]
    pinned_provenance(root,manifest,pins)
    def ck(k):
        return root/"ck"/f"ck_{k:09d}.h5"
    cfg,r,bath,shells = ray_grid(ck(0))
    initial = ck(start_step) if parent is None else parent/f"trial-{start_step}.h5"
    start,prev,_ = read(initial,precise=True)
    end,goal,base = read(ck(step),precise=True)
    if parent is not None:
        if proposal:
            dt=float(attributes(initial,"/meta/dt_next")[0])
            assert dt>0 and prev<goal<clock_after(prev,dt)
            goal=clock_after(prev,dt)
        reference=folder.parent/"bins-1" if proposal else parent
        ref,target,base = read(reference/f"trial-{start_step+1}.h5",precise=True)
        assert ref==cfg and target==goal
        assert base["r"]==r and not control
        saved = history(initial,len(shells))
    assert cfg==start==end
    records,states = [],[]
    if control:
        assert not (folder/"link.csv").exists()
        trace = ((stage,None) for stage in stages(folder))
    else:
        trace = zip(stages(folder),rows(folder/"link.csv"),strict=True)
    for i,(s,e) in enumerate(zip(rows(folder/"sequence.csv"),rows(folder/"ends.csv"),strict=True),start_step+1):
        if parent is not None:
            # Fixed subdivisions prohibit BE. The strict writer omits
            # mode, so independently require both stages below.
            assert int(s["rejected_error"])==int(s["rejected_newton"])==0
            assert s.setdefault("mode","trbdf2")=="trbdf2"
        assert int(s["step"])==int(e["step"])==i and s["mode"] in ("trbdf2","be","be_fallback")
        assert not control or s["mode"]=="be"
        path = folder/f"trial-{i}.h5"
        config,time,state = read(path,precise=True)
        assert cfg==config and r==state["r"]
        assert time==clock_after(prev,float(s["dt_s"]))==(float(s["time_s"]),float(s["time_lo_s"]))
        prev = time
        assert time<=goal
        h = history(path,len(shells))
        low,pairs = energy_pairs(bath,shells,h,state["E_1"],state["ir_lo"])
        first = len(records)
        last = int(e["last"])
        assert first<last
        if parent is not None:
            # Exact history continuity across every accepted step,
            # including both rounding tails and the parent restart.
            assert last==first+2
            assert (folder/f"old-{first+1}.bin").read_bytes()==b"".join(
                struct.pack(f"={len(part)}d",*part) for part in saved)
        for idx in range(first+1,last+1):
            (key,rows_now,old),link = next(trace)
            assert key==idx and rows_now[0]["step"]==i
            expected=h if idx==last else None
            if proposal and idx==first+1:
                expected=midpoint_reference(saved,folder,last)
            record = check_stage(rows_now,old,link,expected=expected,kind=kind)
            if expected is not None:
                assert record["history_error"] < 1e-12
            records.append(record)
        assert record["ok"] and record["theta"]==1.
        if parent is not None:
            midpoint,endpoint = records[first:last]
            assert midpoint["ok"] and midpoint["theta"]==.5
            assert midpoint["dt"]==GAMMA*float(s["dt_s"])
            assert endpoint["dt"]==C2*float(s["dt_s"])
            saved=h
        if s["mode"] in ("be","be_fallback"):
            assert record["dt"]==float(s["dt_s"])
        assert state["E_1"]==[row["end_E"] for row in rows_now]
        assert state["F_1"][1:]==[row["F"] for row in rows_now]
        assert state["T"][0]==float(s["centre_K"]) and state["rho"][0]==float(s["centre_rho"])
        k = record["zone"]-1
        E,J = pairs[k]
        states.append(dict(step=i,mode=s["mode"],dt=float(s["dt_s"]),stage=last,zone=k+1,
            E=float(E),J=float(J),stored_gap=float((E-J)/E),low=float(low),
            history_error=record["history_error"],native=record["native"],continuous=record["continuous"],
            violations=record["violations"],T=state["T"][k],rho=state["rho"][k],
            inner_F=state["F_1"][k],outer_F=state["F_1"][k+1]))
    assert next(trace,None) is None and prev==goal and states
    # Compare like clocks at the last endpoint. A mixed-solver trial is
    # a sensitivity measurement and cannot replace the physical lineage.
    pinned_provenance(root,manifest,pins)
    return records,states,compare(base,state)


def half_step_pairs(prev,coarse,fine):
    """Require every midpoint and endpoint. Retries may add steps."""
    stream = iter(fine)
    for i,row in enumerate(coarse,1):
        dt = float(row["dt_s"])
        for j in (2*i-1,2*i):
            goal = clock_after(prev,dt/2)
            while prev<goal:
                current = next(stream)
                assert int(current["goal"])==j
                time = float(current["time_s"]),float(current["time_lo_s"])
                assert prev<time<=goal and time==clock_after(prev,float(current["dt_s"]))
                prev = time
            assert prev==goal
        assert prev==(float(row["time_s"]),float(row["time_lo_s"]))
        yield int(row["step"]),int(current["step"])
    assert next(stream,None) is None


def compare(base,state):
    changes = []
    for field in ("T","rho","E_1","F_1","u","x_chem_2","x_chem_6"):
        old,new = base[field], state[field]
        for kind in ("absolute","relative"):
            if kind=="relative" and not all(a>0 for a in old):
                continue
            values = [abs(b-a)/(a if kind=="relative" else 1.) for a,b in zip(old,new,strict=True)]
            m = values.index(max(values))
            face = field in ("u","F_1")
            changes.append(dict(field=field,kind=kind,index=m if face else m+1,
                location="face" if face else "shell",original=old[m],trial=new[m],error=values[m]))
    return changes


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("root","pin","folder"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("step",type=int)
    parser.add_argument("out",type=Path)
    parser.add_argument("start",nargs="?",type=int)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--be-control",type=Path,metavar="MATCHED_WINDOW",
                        help="Audit original transport and compare to a matched BE replay")
    mode.add_argument("--halves-of",type=Path,metavar="COARSE_WINDOW",
                      help="Check all half-step clocks and compare the common endpoints")
    mode.add_argument("--refine-trial",type=Path,metavar="PARENT",
                      help="Check one subdivision of the final parent interval")
    args = parser.parse_args()
    start = args.step-1 if args.start is None else args.start
    with localcontext() as ctx:
        ctx.prec = 80
        rec,states,changes = verify(args.root,args.pin,args.folder,args.step,start,
                                   control=args.be_control is not None,parent=args.refine_trial)
        if args.refine_trial:
            parent = args.refine_trial
            seq = list(rows(parent/"sequence.csv"))
            assert int(seq[-1]["step"])==start+1
            n = len(states)
            assert n & (n-1)==0 and args.folder.name==f"bins-{n}"
            assert all(s["mode"]=="trbdf2" and s["dt"]==float(seq[-1]["dt_s"])/n
                       for s in states)
            if n==1:
                file = f"trial-{start+1}.h5"
                subprocess.run(["h5diff","-q",parent/file,args.folder/file],check=True)
        elif args.be_control:
            _,other,_ = verify(args.root,args.pin,args.be_control,args.step,start)
            assert [s["dt"] for s in states]==[s["dt"] for s in other]
            assert all(s["mode"] in ("be","be_fallback") for s in other)
            last = f"trial-{states[-1]['step']}.h5"
            a,b = [read(p/last,precise=True)[2] for p in (args.folder,args.be_control)]
        elif args.halves_of:
            coarse = args.halves_of
            verify(args.root,args.pin,coarse,args.step,start)
            _,initial,_ = read(args.root/"ck"/f"ck_{start:09d}.h5",precise=True)
            pairs = half_step_pairs(initial,rows(coarse/"sequence.csv"),rows(args.folder/"sequence.csv"))
            errors = []
            for i,j in pairs:
                _,t,a = read(coarse/f"trial-{i}.h5",precise=True)
                _,u,b = read(args.folder/f"trial-{j}.h5",precise=True)
                assert t==u and a["r"]==b["r"]
                errors.extend(dict(coarse=i,fine=j,**r) for r in compare(a,b))
    dest = args.out
    dest.mkdir()
    save(dest/"coupling.csv",rec)
    save(dest/"states.csv",states)
    save(dest/"changes.csv",changes)
    if args.be_control:
        save(dest/"transport.csv",compare(a,b))
    elif args.halves_of:
        save(dest/"refinement.csv",errors)
