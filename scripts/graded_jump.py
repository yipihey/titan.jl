"""Test a thin gas discontinuity at the first inward sonic crossing."""
from math import isfinite, pi
from pathlib import Path
import sys

from cloud_centre import L_SUN
from compare_cloud_forces import R_SUN
from compare_line_profiles import write_table
from force_window import saved_frames
from graded_ledger import read
from graded_surface import audit


def crossing(z,face):
    # Interpolate the same signed speed test as the archived stellar estimator.
    i = face-2
    def residual(k):
        return -z[k]["u"]-min(z[k]["cs"],z[k+1]["cs"])
    if not 1<=i<len(z)-1 or not residual(i-1)<0<=residual(i):
        raise ValueError("Unbracketed sonic point")
    f = -residual(i-1)/(residual(i)-residual(i-1))
    return z[i-1]["r"]+f*(z[i]["r"]-z[i-1]["r"])


def sample(z,frame,k):
    if not 0<k<len(z)-1:
        raise ValueError("Expected an interior shell")
    a,b = z[k-1],z[k]
    r = (a["r"]+b["r"])*R_SUN/2
    line = (frame["h2_L"][k-1]+frame["h2_L"][k])/2
    conv = frame["L_conv"][k]+frame["L_cond"][k]
    return dict(r=r,rho=b["rho"],p=b["p"],e=b["e"],cs=b["cs"],u=(a["u"]+b["u"])/2,
                pt=b["pt"],erad=b["erad"],continuum=(a["flux"]+b["flux"])/2,
                line=line*L_SUN/(4*pi*r*r),transport=conv*L_SUN/(4*pi*r*r))


def fluxes(z,speed,zero):
    # Subtract a common reference specific energy before testing energy flux.
    v = z["u"]-speed
    mass = z["rho"]*v
    h = z["e"]-zero+z["p"]/z["rho"]+0.5*v*v
    return dict(mach=-v/z["cs"],mass=mass,momentum=z["p"]+mass*v,energy=mass*h)


def compare(inner,outer,speed):
    a,b = (fluxes(z,speed,outer["e"]) for z in (inner,outer))
    values = {}
    for key in ("mass","momentum","energy"):
        scale = max(abs(a[key]),abs(b[key]))
        values[key] = (a[key]-b[key])/scale if scale else 0.
    return dict(inner_mach=a["mach"],outer_mach=b["mach"],**values)


def measure(root,folder):
    rows = list(audit(root,folder,with_profiles=True))
    if len(rows)<3:
        raise ValueError("Need three successive sonic points")
    points = [crossing(z,row["sonic"]) for row,z,_ in rows]
    frames = saved_frames(root,rows[1][0]["step"],rows[-2][0]["step"])
    for i,(step,time,frame) in enumerate(frames,1):
        row,z,diag = rows[i]
        if step!=row["step"] or time!=float(diag["time_s"]):
            raise ValueError("Mismatched frame")
        dt0,dt1 = row["dt"],rows[i+1][0]["dt"]
        left = R_SUN*(points[i]-points[i-1])/dt0
        right = R_SUN*(points[i+1]-points[i])/dt1
        speed = (dt1*left+dt0*right)/(dt0+dt1)
        # Index of the inner shell ending at the first supersonic face.
        k = row["sonic"]-2
        for offset in (0,1):
            a,b = sample(z,frame,k-offset),sample(z,frame,k+1+offset)
            # Independent speed required by the planar mass jump alone.
            if a["rho"]<=b["rho"]:
                raise ValueError("Expected a denser inner shell")
            mass_speed = (a["rho"]*a["u"]-b["rho"]*b["u"])/(a["rho"]-b["rho"])
            data = dict(nz=len(z),step=step,face=k+2,offset=offset,r_solar=points[i],
                        left=left,right=right,speed=speed,mass_speed=mass_speed,**compare(a,b,speed))
            for label,side in (("inner",a),("outer",b)):
                data.update({label+"_"+key:value for key,value in side.items()})
            if not all(map(isfinite,data.values())):
                raise ValueError("Nonfinite jump data")
            yield data


if __name__=="__main__":
    if len(sys.argv)!=3:
        raise SystemExit("Expected RUN PROFILE_DIRECTORY")
    write_table(sys.stdout,list(measure(*map(Path,sys.argv[1:]))))
