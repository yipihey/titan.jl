"""Rebuild face fluxes and signed shell rates on pinned cloud or trial snapshots.

python3 -B test/check_branch_faces.py RUN PIN TABLES NEW_OUT FACE,... [--trial FACES --parent CLOUD]
A trial requires the earlier independent two-face measurements.
"""
import argparse
from itertools import groupby
import math
from pathlib import Path
import struct
import tomllib

from check_radiation_trace import rows, save
from cloud_prefix import clock, file_digest
from compare_cloud_states import read, shell_volume
from compare_cloud_forces import halo_mass
from force_window import G, saved_frames

MODES = ("native","balance","harmonic","branch","raw","law","evolved")


def tables(path):
    def cast(row):
        return {k:int(v) if k in ("step","zone","face") else float(v) for k,v in row.items()}
    return {step:list(group) for step,group in groupby(map(cast,rows(path)),key=lambda r:r["step"])}


def check_face(f,inner,outer):
    # For A_c = A_d = A_s = 1, alpha_mlt = 1.5, eliminate the pressure
    # scale height using the archived buoyancy and the normalized flux.
    rho = (inner["rho"]+outer["rho"])/2
    T = (inner["T"]+outer["T"])/2
    cp_floor = 1.5*(inner["pg"]+outer["pg"])/(2*rho*T)
    q = sum(t["cp"]*t["delta"]/(t["delta"]**2+1e-12) for t in (inner,outer))/2
    cp = (inner["cp"]+outer["cp"])/2
    def lifted(x):
        return (cp_floor+x+math.hypot(x-cp_floor,0.05*cp_floor))/2
    harmonic = 2 / sum(1/(t["rho"]*t["T"]) for t in (inner,outer))
    # The two terms in the average can nearly cancel. Bound independent
    # changes in operation order using the sum of absolute contributions.
    scale = sum(abs(t["cp"]*t["delta"]/(t["delta"]**2+1e-12)) for t in (inner,outer))
    assert abs(q-f["qh"])<=8*math.ulp(scale)
    assert cp_floor==f["minimum_cp"]
    assert abs(f["qflux"]-lifted(q))<=16*math.ulp(scale+cp_floor)
    assert abs(f["cp_rad"]-lifted(cp))<=16*math.ulp(abs(cp)+cp_floor)
    assert math.isclose(f["Tf"]*rho,harmonic,rel_tol=8*math.ulp(1.))
    speed = f["speed"]
    for k,drive in (("branch","drive"),("law","law_drive"),("raw","raw_drive")):
        expect = 0. if speed<=0 else (0.75*harmonic*f["qflux"]*speed*f[drive]/
                                       (1+2*f["a"]*f["U"]/speed))
        assert math.isclose(expect,f[k],rel_tol=16*math.ulp(1.)), (f,k,expect)
    # The velocity scale, pressure scale height and mapped heat capacity
    # are positive. Check each flux sign without using the exported drive.
    for key,pressure,gamma in (("branch","pressure","mapped"),("evolved","ambient","mapped"),
                               ("raw","pressure","raw"),("law","pressure","law")):
        if speed<=0:
            assert f[key]==0
            continue
        dp = math.log(outer[pressure]/inner[pressure])
        drho = math.log(outer["rho"]/inner["rho"])
        drive = drho-dp/((inner[gamma]+outer[gamma])/2)
        assert (drive>0,drive<0)==(f[key]>0,f[key]<0), (key,f,drive)


def audit(root,pin,folder,out,faces,trial,parent):
    hashes = {p:digest for digest,p in (line.split() for line in pin.read_text().splitlines())}
    zones, records = (tables(folder/(name+".csv")) for name in ("zones","faces"))
    assert records and list(zones)==sorted(records)
    if trial:
        if not parent:
            raise ValueError("Expected the parent cloud for trial gravity")
        reference = {(int(r["step"]),int(r["face"])):float(r["flux"]) for r in rows(trial)}
        assert {k for k,j in reference}.issuperset(records)
    background = parent if trial else root
    halo = tomllib.loads((background/"boundary.toml").read_text())["ext_halo"]
    cfg = tomllib.loads((background/"config.toml").read_text())
    assert cfg["convection"]["alpha_mlt"]==1.5 and cfg["hydro"]["gravity"]=="newtonian"
    summary, selected, shells = [], [], []
    for step,items in records.items():
        name = f"trial-{step}.h5" if trial else f"ck/ck_{step:09d}.h5"
        path = root/name
        assert file_digest(path)==hashes[name]
        _,t,state = read(path,precise=True,include_h2=False)
        _,_,dt,_ = clock(path,precise=True)
        if not trial:
            (_,time,frame), = saved_frames(root,step,step,precise=True)
            assert time==t
        z = zones[step]
        r = state["r"]
        assert len(z)==len(items)+1==len(r)-1
        for i,x in enumerate(z):
            assert x["zone"]==i+1 and (x["time_s"],x["time_lo_s"])==t
            assert state["rho"][i]==x["rho"] and state["T"][i]==x["T"]
            tau2 = x["tau"]*x["tau"]
            d = x["raw"]-0.8
            assert x["wt"]==tau2/(1+tau2)
            assert x["mapped"]==0.8+0.5*(d+math.sqrt(d*d+1e-8))
        for j,f in enumerate(items,1):
            assert j==f["face"] and r[j]==f["r"] and state["w"][j]==f["speed"]
            if not trial:
                assert struct.unpack("f",struct.pack("f",f["native"]))[0]==frame["parcel_flux"][j-1]
            elif (step,j) in reference:
                assert f["native"]==reference[step,j]
            a,b = z[j-1:j+1]
            check_face(f,a,b)
            f["jump"] = a["T"]-b["T"]
            if j in faces:
                focus = ("wt","raw","mapped","law","cp","delta","rho","pressure","ambient")
                thermal = {side+"_"+k:x[k] for side,x in (("inner",a),("outer",b)) for k in focus}
                gravity = G*(state["m"][j]+halo_mass(halo,r[j]))/r[j]**2
                selected.append(dict(**f,inner_K=a["T"],outer_K=b["T"],gravity=gravity,**thermal))
        assert set(faces).issubset(range(1,len(z)))
        rates = []
        for i,x in enumerate(z):
            mass = x["rho"]*shell_volume(r[i],r[i+1])
            def rate(key):
                return ((r[i]**2*items[i-1][key] if i else 0.)-
                        (r[i+1]**2*items[i][key] if i<len(items) else 0.))*4*math.pi/mass
            rates.append(dict(step=step,shell=i+1,T=x["T"],dt_s=dt,mass=mass,
                              **{k:rate(k) for k in MODES}))
        peaks = {k:max(rates,key=lambda r:abs(r[k]))["shell"] for k in MODES}
        keep = set(peaks.values()) | set(faces) | {f+1 for f in faces}
        shells.extend(r for r in rates if r["shell"] in keep)
        for k in MODES:
            peak = peaks[k]
            active = sum(f[k]!=0 for f in items)
            summary.append(dict(step=step,mode=k,faces=len(items),active=active,
                hotter=sum(f[k]*f["jump"]<0 for f in items),
                reversed=sum(f[k]*f["native"]<0 for f in items),
                peak_shell=peak,peak_rate=rates[peak-1][k],
                below_gamma=sum(x["raw"]<0.8 for x in z),
                below_law=sum(x["law"]<0.8 for x in z),
                below_q=sum(f["qh"]<f["minimum_cp"] for f in items),
                below_cp=sum(a["cp"]+b["cp"]<2*f["minimum_cp"] for a,b,f in zip(z,z[1:],items)),
                changed_drive=sum((f["drive"]>0)!=(f["raw_drive"]>0) for f in items),
                changed_law=sum((f["drive"]>0)!=(f["law_drive"]>0) for f in items)))
    out.mkdir()
    for name,data in (("summary",summary),("selected",selected),("shells",shells)):
        save(out/(name+".csv"),data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("root","pin","folder","out"):
        parser.add_argument(key,type=Path)
    parser.add_argument("faces",type=lambda s:list(map(int,s.split(","))))
    parser.add_argument("--trial",type=Path)
    parser.add_argument("--parent",type=Path)
    audit(**vars(parser.parse_args()))
