"""Cross-check staggered turbulent work against the speed row and the gas source.

Pass the two individual replay directories, the red power and original
stage directories, and a fresh output directory. Input powers are erg/s.
"""
import math
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[4]/"test"))
from check_radiation_trace import rows, save

GAMMA = 2 - math.sqrt(2)
B = (1-GAMMA)**2/(GAMMA*(2-GAMMA))
C = (1-GAMMA)/(2-GAMMA)


def table(root,name,point):
    return [{k:float(v) for k,v in row.items() if k!="point"}
            for row in rows(root/(name+".csv")) if row["point"]==point]


def relative(residual,scale):
    if not scale:
        assert residual==0
        return 0.
    return abs(residual)/scale


def stage(root,point):
    z = table(root,"zones",point)
    f = table(root,"faces",point)
    n = len(z)
    assert n>1 and len(f)==n+1 and all(j==x["j"] for j,x in enumerate(f,1))
    assert all(k==x["k"] for k,x in enumerate(z,1))
    assert all(math.isfinite(v) for row in f+z for v in row.values())
    dt = z[0]["dt"]
    assert dt>0 and all(row["dt"]==dt for row in z)
    for j,a in enumerate(z):
        heat = -0.5*(f[j]["power"]+f[j+1]["power"])
        if not j:
            heat -= 0.5*f[0]["power"]
        if j==n-1:
            heat -= 0.5*f[n]["power"]
        assert heat==a["gas"]
    # Use independent mass, pressure, storage and donor arithmetic.
    # Account for the one-sided outer dual volumes separately.
    energy,initial,checks,terms = [],[],[],[]
    history_new,history_old = [],[]
    def donor(j,v):
        rate = (f[j]["mdot"]+f[j+1]["mdot"])/2
        up = f[j if rate>=0 else j+1]["speed"]
        return rate*(up-v)**2
    for j,a in enumerate(f):
        def pair(k):
            return ((z[j-1][k] if j else 0.)+(z[j][k] if j<n else 0.))/2
        mn,mo,m = pair("new_m"),pair("old_m"),pair("mass")
        v,w,o = a["speed"],a["new_w"],a["old_w"]
        energy.append(mn*w*w)
        initial.append(mo*o*o)
        # StageHistory computes the square first, whereas the exchange
        # multiplies from the left. Preserve that last-bit distinction.
        history_new.append(mn*(w*w))
        history_old.append(mo*(o*o))
        assert a["storage"]==(energy[-1]-initial[-1])/dt
        work = sum(s["pressure"]*s["volume_rate"] for s in z[max(0,j-1):j+1])/2
        assert work==a["work"]
        def transport(k):
            return z[k]["adv"]+z[k]["dif"] if 0<=k<n else 0.
        assert a["power"]==a["storage"]+(transport(j)-transport(j-1))+work
        if not (0<j<n):
            assert v==w==o==a["luminosity"]==0.
            continue
        # The two diffusion terms cancel in the difference of energy and
        # speed rows. This expression contains no diffusion coefficient.
        mass_defect = (mn-mo)/dt+(f[j+1]["mdot"]-f[j-1]["mdot"])/2
        pieces = dict(buoyant=2*v*m*a["buoy"],drag=2*v*m*(a["rate"]-a["buoy"]),
                      equation=2*v*m*a["equation"]/dt,continuity=v*v*mass_defect,
                      centering=(mn*(w-v)**2-mo*(o-v)**2)/dt,
                      donor=donor(j,v)-donor(j-1,v),work=work)
        residual = a["power"]-math.fsum(pieces.values())
        scale = (sum(map(abs,pieces.values()))+(energy[-1]+initial[-1])/dt+
                 abs(transport(j))+abs(transport(j-1)))
        checks.append((residual,scale))
        terms.append(pieces)
    scale = sum(s for _,s in checks)
    err = relative(sum(abs(e) for e,_ in checks),scale)
    worst = max(relative(e,s) for e,s in checks)
    return dict(dt=dt,z=z,f=f,energy=energy,initial=initial,err=err,terms=terms,
                worst=worst,history_new=history_new,history_old=history_old)


def interval(root,k):
    a,b = [stage(root,point) for point in ("tr","bdf")]
    info, = rows(root/"substeps.csv")
    dt = float(info["dt_used"])
    assert a["dt"]==GAMMA*dt and b["dt"]==C*dt
    assert int(info["step"])==int(root.name.split("-")[1]) and len(a["z"])==len(b["z"])
    def integral(get):
        return dt*(GAMMA*(1+B)*get(a)+C*get(b))
    def shell(s,j):
        return s["f"][j]["luminosity"]-s["f"][j+1]["luminosity"]
    # Correct the kinetic energy of the auxiliary BDF history to the
    # extrapolated kinetic energy. Half goes to each adjacent gas shell.
    corr = [mid+B*(mid-first)-star for first,mid,star in
            zip(a["history_old"],a["history_new"],b["history_old"],strict=True)]
    assert corr[0]==corr[-1]==0
    gas = integral(lambda s:math.fsum(r["gas"] for r in s["z"]))
    pdv = integral(lambda s:math.fsum(r["pressure"]*r["volume_rate"] for r in s["z"]))
    change = math.fsum(y-x for x,y in zip(a["initial"],b["energy"]))
    residual = math.fsum([change,gas,pdv,*corr])
    scale = math.fsum(a["initial"]+b["energy"])+abs(gas)+abs(pdv)+sum(map(abs,corr))
    # Retain both faces of both selected shells. A resting face can still
    # receive pressure work from a shell with a moving neighbor.
    assert 1<k<len(a["z"])-1
    local = []
    for i in range(k-1,k+2):
        face = {key:integral(lambda s:s["terms"][i-1][key]) for key in a["terms"][i-1]}
        q = integral(lambda s:s["f"][i]["power"])
        local.append(dict(history=root.name,face=i,integrated_power=q,correction=corr[i],**face))
    line = dict(history=root.name,dt_s=dt,face=k,initial=math.fsum(a["initial"]),
                final=math.fsum(b["energy"]),change=change,gas=gas,work=pdv,
                correction=math.fsum(corr),residual=residual,fraction=relative(residual,scale),
                tr_defect=a["err"],bdf_defect=b["err"],tr_max=a["worst"],bdf_max=b["worst"])
    adjacent = []
    for j in (k-1,k):
        exchange = integral(lambda s:s["z"][j]["gas"])
        adjust = (corr[j]+corr[j+1])/2
        heat = integral(lambda s:shell(s,j))
        adjacent.append(dict(history=root.name,shell=j+1,enthalpy=heat,
                             gas=exchange,correction=adjust,combined=exchange+adjust))
    return line,local,adjacent


def compare(base,stream,out):
    records = []
    assert {p.name for p in base.iterdir()}=={p.name for p in stream.iterdir()}
    for root in sorted(base.iterdir()):
        other = stream/root.name
        for file in ("zones","faces","resolution","radiation"):
            path = file+".csv"
            assert (root/path).read_bytes()==(other/path).read_bytes(), (root.name,path)
        a, = rows(root/"substeps.csv")
        b, = rows(other/"substeps.csv")
        assert a["mode"]=="trbdf2" and int(a["rejected_newton"])==int(a["rejected_error"])==0
        costs = dict(history=root.name,dt_s=a["dt_used"],newton=a["niters"],gmres=a["gmres"],
                     before_s=a.pop("wall_s"),after_s=b.pop("wall_s"),
                     before_bytes=a.pop("allocated_bytes"),after_bytes=b.pop("allocated_bytes"))
        assert a==b,root
        records.append(costs)
    save(out/"cost.csv",records)


def red_pressure(red,stages):
    # Fixed Eulerian grid. Integrate the pressure difference times area,
    # then normalize by the final dual mass as in the momentum audit.
    impulse = rows(Path(__file__).resolve().parents[1]/"ir-response/red/impulse.csv")
    result = []
    for step,ref in zip(range(37,42),(r for r in impulse if r["first"]==r["last"]),strict=True):
        k = int(ref["face"])
        assert k==119 and int(ref["first"])==step
        profile = rows(stages/str(step)/"shells.csv")[k-1]
        assert int(profile["shell"])==k and int(profile["step"])==step
        r = float(profile["outer_cm"])
        area = 4*math.pi*r*r
        root = red/f"red-{step}"
        tr,bdf = [table(root,"zones",p) for p in ("tr","bdf")]
        mass = (bdf[k-1]["new_m"]+bdf[k]["new_m"])/2
        dt = float(ref["duration_s"])
        assert mass==float(ref["final_mass_g"]) and dt==float(profile["dt_used"])
        def force(z):
            return area*(z[k-1]["pressure"]-z[k]["pressure"])
        turb = dt*(GAMMA*(1+B)*force(tr)+C*force(bdf))/mass
        total = dt*float(ref["pressure"])
        result.append(dict(step=step,face=k,r_cm=r,total_cm_s=total,turbulent_cm_s=turb,
                           remainder_cm_s=total-turb))
    return result


def red_pulse(red,stages,out):
    data = [interval(red/f"red-{step}",119) for step in range(37,42)]
    reference = rows(Path(__file__).resolve().parents[1]/"ir-response/red/shells.csv")
    shells = [row for x in data for row in x[2]]
    for ref,row in zip(reference,shells,strict=True):
        assert row["history"]=="red-"+ref["step"] and row["shell"]==int(ref["shell"])
        assert row["enthalpy"]==float(ref["heat_erg"])
        row["thermal_scale"] = float(ref["thermal_scale_erg"])
        row["fraction"] = row["combined"]/row["thermal_scale"]
    save(out/"red-energy.csv",[x[0] for x in data])
    save(out/"red-shells.csv",shells)
    save(out/"red-pressure.csv",red_pressure(red,stages))


if __name__=="__main__":
    base,root,red,stages,out = map(Path,sys.argv[1:])
    data = [interval(root/name,face) for name,face in (
        ("fine-69",138),("fine-75",138),("fine-93",138),("dense-240",16),("dense-280",16))]
    out.mkdir()
    red_pulse(red,stages,out)
    compare(base,root,out)
    save(out/"energy.csv",[x[0] for x in data])
    save(out/"terms.csv",[row for x in data for row in x[1]])
    save(out/"shells.csv",[row for x in data for row in x[2]])
