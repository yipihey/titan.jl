"""Compare shell-32 history sensitivity with direct propagation at fixed sources."""
from math import exp, fsum, isfinite, pi
from pathlib import Path
import sys

from check_hot_background import C
from check_ir_face_balance import BATH, STAGES, reconstruct
from cloud_retry_cost import C2, GAMMA
from check_precision_defect import checkpoint, checkpoint_config, read, records, save
from cloud_ir_chords import chords
from cloud_ir_profile import weights
from cloud_ledger_balance import consistent
from cloud_prefix import pinned_provenance
from cloud_ray_balance import history
from cloud_spectrum import check

B = STAGES[0][1]-1


def pulse(length, delay, chi, depth, mean, h):
    """Pulse duration and delay in cm. Return exact fluences per area weight.

    A perturbation in the old incident mode decays along the half chord.
    Extinction over the remaining distance exactly cancels that dependence.
    The emergent perturbation is constant from delay to delay + length.
    """
    x = chi*length
    transmitted = mean * exp(-depth)
    direct = transmitted * length * exp(-x)/weights(x)[0]
    uniform = transmitted * length * weights(x)[0]
    implicit = direct * exp(-delay/h)*weights(length/h)[0]/h
    # The square of the implicit sweep has the Erlang kernel z*exp(-z).
    w,v = weights(length/h)
    twice = implicit * (delay/h + (length/h)*(w-v)/w)
    return direct, uniform, implicit, twice


def propagate(r, rows, h, nodes):
    """Unscattered propagation to the outside of the last shell, before matching."""
    n = len(rows)
    area = 4*pi*r[n]**2
    check(h>0 and len(r)==n+1 and r[0]==0 and n>0, "Invalid pulse grid")
    terms = []
    for i,row in enumerate(rows):
        for a, lengths in chords(r,i,nodes):
            L = lengths[-1]
            delay = L+2*fsum(lengths[:-1])
            depth = L*rows[-1]["chi"]+2*fsum(
                ell*w["chi"] for ell,w in zip(lengths[:-1],rows[i:-1],strict=True))
            if not nodes:
                consistent(row["area"],a,a,2)
                consistent(row["length"],L,r[n],8)
            for s,t,d in (("outward",0.,0.),("inward",delay,depth)):
                q = pulse(L,t,rows[-1]["chi"],d,row[s],h)
                terms.append((a*L*row[s]/area, *(a*x/area for x in q)))
    stored,direct,uniform,implicit,twice = map(fsum,zip(*terms))
    return dict(stored=stored, direct=direct, uniform=uniform, implicit=C*implicit, twice=C*twice)

def response(tr):
    """TR-BDF2 on the same continuous, frozen chord problem as the direct pulse."""
    last = 2*(1+B)*tr["twice"] - (1+2*B)*tr["implicit"]
    mean = (1-C2)*tr["implicit"] + C2*last
    return last,mean


def shell32(path, n):
    """Read the two words for each direction directly from the archived checkpoint."""
    columns = history(path,n)
    values = []
    for i in range(32):
        index = i*n-i*(i-1)//2 + 31-i
        values.append([fsum((BATH,float(columns[d][index]),float(columns[d+2][index])))
                       for d in range(2)])
    return values


def projection(rows, old, mid, previous, current, j):
    """Separate the old and newly projected terms using independent saved means."""
    a,c = (1.,0.) if j==1 else (-(1+2*B),2*(1+B))
    previous_rows, current_rows = [],[]
    for row,start,end in zip(rows,old,mid,strict=True):
        p,t = row.copy(),row.copy()
        length = row["length"]
        _,v = weights(length*rows[-1]["chi"])
        emission = length*(rows[-1]["source"]+BATH*rows[-1]["chi"])
        for key,x,y in zip(("inward","outward"),start,end,strict=True):
            # The stored TR field is the extrapolated endpoint. Return
            # to the stage mean before undoing its multiplicative shift.
            mean = (x+y)/2
            p[key] = a*previous*x
            t[key] = c*current*mean
            magnitude = abs(p[key])+abs(t[key])
            consistent(p[key]+t[key],row[key],magnitude,2*len(rows)+12)
            incident = a*x+c*mean
            check(min(incident,incident-row[key]) >= emission*v,
                  "Incident-mode response does not apply at this intensity")
        previous_rows.append(p)
        current_rows.append(t)
    return previous_rows,current_rows


def compare(table, root, initial_file, radii, paths):
    raw = iter(records(table.with_suffix(".csv.pulse.csv")))
    faces = iter(r for r in records(table) if int(r["face"])==33)
    r = radii[:33]
    area = 4*pi*r[-1]**2
    volume = 4*pi/3*(r[-1]-r[-2])*(r[-1]**2+r[-1]*r[-2]+r[-2]**2)
    crossing = 2*r[-1]/C
    stages,steps = [],[]
    for name,parts in paths.items():
        prior = previous = 0.
        old = shell32(initial_file,len(radii)-1)
        for item in records(root/name/"sequence.csv"):
            step,dt = int(item["step"]),float(item["dt_s"])
            check(GAMMA*dt>crossing,"A pulse may still be crossing at the TR endpoint")
            mid_field = shell32(root/name/f"tr-only-{step}.h5",len(radii)-1)
            inputs = []
            for j,(factor,_) in enumerate(STAGES,1):
                face = {k:float(x) for k,x in next(faces).items()}
                rows = [{k:float(x) for k,x in next(raw).items()} for _ in range(32)]
                first = rows[0]
                check((face["name"],face["step"],face["j"])==(parts,step,j),"Wrong face")
                for i,row in enumerate(rows,1):
                    check(all(map(isfinite,row.values())) and row["chi"]>0 and
                          (row["parts"],row["step"],row["j"],row["dt"],row["k"])==
                          (parts,step,j,dt*factor,i) and row["raw"]==first["raw"] and
                          row["raw32"]==first["raw32"], "Wrong pulse record")
                h = C*(.5 if j==1 else 1.)*first["dt"]
                z = propagate(r,rows,h,0)
                recorded = C*(first["raw"]-first["raw32"])/area
                consistent(face["raw"],C*first["raw"]/area,abs(face["raw"]),3)
                # The raw sweep is the difference of two disk sums with 32 rings each.
                consistent(z["implicit"],recorded,abs(face["raw"]),2*len(rows)+4)
                if j==1:
                    mid = face["shift"]
                    current = mid/face["mean"]
                    expected = prior
                    check(all(row[key]>=0 for row in rows for key in ("inward","outward")),
                          "Expected a nonnegative prior adjustment in this interval")
                    tr = z
                    fine = [propagate(r,rows,h,n) for n in (16,64,256)]
                else:
                    expected = 2*(1+B)*mid-(1+2*B)*prior
                    prior = face["shift"]
                # Integrating all perturbations must recover the independently
                # recorded shell energy adjustment, including BDF extrapolation.
                consistent(z["stored"],volume*expected/area,volume*abs(expected)/area,2*len(rows)+8)
                p,t = projection(rows,old,mid_field,previous,current,j)
                past = propagate(r,p,h,0)["implicit"]
                fresh = propagate(r,t,h,0)["implicit"]
                consistent(past+fresh,z["implicit"],abs(past)+abs(fresh),2*len(rows)+8)
                inputs.append(z["implicit"])
                stages.append(dict(parts=parts,step=step,j=j,implicit_s=h/C,
                                   measured=recorded,defect=z["implicit"]-recorded,
                                   past=past,fresh=fresh,**z))
            previous = prior/face["mean"]
            old = shell32(root/name/f"trial-{step}.h5",len(radii)-1)
            end,mean = response(tr)
            steps.append(dict(parts=parts,step=step,dt=dt,crossing=crossing,
                direct=tr["direct"]/dt,uniform=tr["uniform"]/dt,stored=tr["stored"]/dt,
                direct16=fine[0]["direct"]/dt,direct64=fine[1]["direct"]/dt,
                direct256=fine[2]["direct"]/dt,tr=tr["implicit"],end=end,mean=mean,
                raw_history=(1-C2)*inputs[0]+C2*inputs[1],
                past=(1-C2)*inputs[0]+C2*past,fresh=C2*fresh))
    check(next(raw,None) is None and next(faces,None) is None,"Trailing pulse records")
    return stages, steps


def averages(steps,paths):
    for n in paths.values():
        rows = [r for r in steps if r["parts"]==n]
        seconds = fsum(r["dt"] for r in rows)
        check(len(rows)==n and seconds>0,"Incomplete time interval")
        def avg(k):
            return fsum(r[k]*r["dt"] for r in rows)/seconds
        yield dict(parts=n,seconds=seconds,
                   **{k:avg(k) for k in ("direct","uniform","direct256","mean",
                                         "past","fresh","raw_history")})


def audit(trial, root, data, out):
    paths = {str(n):n for n in (1,2,4)}
    pinned_provenance(trial,trial/"pin/prefix.sha256",range(1458,1460))
    cfg,start,initial = read(checkpoint(trial,1458),precise=True)
    _,stop,_ = read(checkpoint(trial,1459),precise=True)
    check(checkpoint_config(cfg)["radiation"].get("ir_rings",1)==1,"Expected single rings")
    table = data/"replay.csv"
    stages,steps = compare(table,root,checkpoint(trial,1458),initial["r"],paths)
    reconstruct(root,table,out,paths,1459,cfg,initial,start,stop,
                lambda name, step: root/name/f"tr-only-{step}.h5")
    save(out/"pulse.csv",stages)
    save(out/"propagation.csv",steps)
    save(out/"interval.csv",averages(steps,paths))


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
