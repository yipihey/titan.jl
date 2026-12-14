"""Check the pressure operator independently at recorded cloud faces.

python3 -B test/check_cloud_stress.py RAW NEW_OUT FACE,... [MANAGED_RUN]
"""
import math
from pathlib import Path
import struct
import sys

from check_branch_faces import tables
from check_radiation_trace import save
from force_window import saved_frames

f32 = struct.Struct("<f")


def single(x):
    return f32.unpack(f32.pack(x))[0]


def check_face(f,x,y):
    area_mass = 4*math.pi*f["r"]**2/((x["dm"]+y["dm"])/2)
    pressure = (x["gas"]+x["turb"])-(y["gas"]+y["turb"])
    assert math.isclose(f["pressure"],pressure*area_mass,rel_tol=8*math.ulp(1.))
    g = -f["grav"]
    assert g>0 and x["bath"]==y["bath"]>0
    nr = math.log(y["rho"]/x["rho"])
    # Order the ratio with the smaller value below the line. Form tiny
    # differences before adding any common background. This independently
    # tests the sign count for cancellation in log((P2+B)/(P1+B)).
    def jump(diff,lo,hi):
        return math.copysign(math.log1p(abs(diff)/min(lo,hi)),diff)
    stable_rho = jump(y["rho"]-x["rho"],x["rho"],y["rho"])
    sensitivity = {}
    def evaluate(key,ambient,offset):
        gamma = "gamma" if ambient else "frozen"
        def pressure(z):
            p = z["gas"]+z["stress"] if ambient else z["gas"]
            return p+offset
        a,b = pressure(x),pressure(y)
        mean = (x[gamma]+y[gamma])/2
        term = math.log(b/a)/mean
        # Invert the harmonic combination of radius and hydrostatic
        # scale height. The normalization is positive even for infall.
        inverse = g*(x["rho"]+y["rho"])/(a+b)+1/f["r"]
        val = f[key]*f["dr"]*inverse
        assert abs(val-(nr-term)) <= 16*math.ulp(abs(term)+abs(nr)), (f,key,val,nr,term)
        diff = [y["gas"],-x["gas"]]
        if ambient:
            diff.extend([y["stress"],-x["stress"]])
        reduced = stable_rho-jump(math.fsum(diff),a,b)/mean
        sensitivity[key] = (reduced>0)!=(val>0)
        return nr-term
    d = evaluate("drive",True,0.)
    shift = evaluate("shift",True,x["bath"])
    gas = evaluate("gas",False,0.)
    bath = evaluate("gas_bath",False,x["bath"])
    # Invert the saved heat flux to recover the linear density
    # deficit independently of eddy loss and the velocity scale.
    if f["speed"]:
        def avg(k):
            return (x[k]+y[k])/2
        deficit = f["flux"]*avg("delta")/(avg("rho")*avg("T")*avg("cp")*f["speed"])
    else:
        deficit = 0.75*f["drive"]  # alpha_mlt/2, zero loss at rest
    assert math.isfinite(deficit)
    return dict(step=f["step"],face=f["face"],speed=f["speed"],inner_K=x["T"],outer_K=y["T"],
                gravity=g,pressure_g=f["pressure"]/g,radiation_g=f["force"]/g,ir_g=f["ir_force"]/g,
                stress_gradient_g=(x["stress"]-y["stress"])*area_mass/g,
                gas_inner=x["gas"],gas_outer=y["gas"],stress_inner=x["stress"],stress_outer=y["stress"],
                bath=x["bath"],dlnrho=nr,native=d,shift=shift,frozen=gas,frozen_bath=bath,
                flux=f["flux"],shift_flux=f["shift_flux"],deficit=deficit,
                pressure_scale=deficit*f["pressure"],gravity_scale=deficit*g,
                sensitive=int(any(sensitivity.values())))


def check(raw,out,focus,run=None):
    zones,faces = (tables(raw/(k+".csv")) for k in ("zones","faces"))
    assert list(zones)==list(faces) and zones
    summary,selected = [],[]
    for step,fs in faces.items():
        z = zones[step]
        assert len(z)==len(fs)+1 and set(focus).issubset(range(1,len(z)))
        if run:
            (_,_,frame), = saved_frames(run,step,step)
            assert len(frame["mom_pressure"])==len(z)
        data = []
        for i,f in enumerate(fs):
            assert z[i]["zone"]==f["face"]==i+1 and z[i+1]["zone"]==i+2
            if run:
                for saved,key in (("mom_gravity","grav"),("mom_pressure","pressure"),
                                  ("mom_radiation","force"),("parcel_flux","flux")):
                    assert frame[saved][i]==single(f[key])
                assert frame["parcel_drive"][i]==single(0.75*f["drive"])
                assert frame["cv_gam1"][i]==single(z[i]["gamma"])
            r = check_face(f,z[i],z[i+1])
            if run:
                assert frame["parcel_deficit"][i]==single(r["deficit"])
                assert frame["parcel_buoyancy"][i]==single(r["gravity_scale"]/4)
            data.append(r)
            if i+1 in focus:
                selected.append(r)
        def count(a,b):
            return sum((r[a]>0)!=(r[b]>0) for r in data)
        def peaks(k):
            return max(data,key=lambda r:abs(r[k]))
        peak = max(data,key=lambda r:abs(r["shift_flux"]-r["flux"]))
        force = peaks("radiation_g")
        summary.append(dict(step=step,faces=len(data),native_changes=count("native","shift"),
                            frozen_changes=count("frozen","frozen_bath"),
                            sensitive=sum(r["sensitive"] for r in data),
                            flux_changes=sum(r["flux"]*r["shift_flux"]<0 for r in data),
                            peak_force=force["radiation_g"],force_face=force["face"],
                            delta_flux=peak["shift_flux"]-peak["flux"],flux_face=peak["face"]))
    out.mkdir()
    save(out/"summary.csv",summary)
    save(out/"selected.csv",selected)


if __name__=="__main__":
    check(Path(sys.argv[1]),Path(sys.argv[2]),list(map(int,sys.argv[3].split(","))),
          Path(sys.argv[4]) if len(sys.argv)>4 else None)
