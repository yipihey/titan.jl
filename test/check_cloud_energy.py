"""Cross-check cloud_energy.jl and cloud_acoustics.py against stored profiles.

python3 -B test/check_cloud_energy.py RUN DIRECTORY > comparison.csv
"""
import csv
from itertools import groupby
import math
from pathlib import Path
import struct
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_acoustics import dual_mass
from cloud_centre import L_SUN
from compare_cloud_states import checkpoint_frames, shell_volume


def f32(v):
    return struct.unpack("<f",struct.pack("<f",v))[0]


def numbers(path):
    with path.open() as f:
        for row in csv.DictReader(f):
            yield {k:float(x) if x else None for k,x in row.items()}


def compare(a,zones,f,s):
    n = len(zones)
    if n<2 or [z["zone"] for z in zones]!=list(range(1,n+1)):
        raise ValueError("Expected contiguous shells from centre")
    for k,z in enumerate(zones):
        if (z["step"]!=a["step"] or z["time_s"]!=a["time_s"] or
                z["T_K"]!=s["T"][k] or z["rho"]!=s["rho"][k] or
                z["u_outer"]!=s["u"][k+1] or z["mass_g"]!=s["rho"][k]*shell_volume(*s["r"][k:k+2])):
            raise ValueError("Mismatched endpoint or shell")
        if f32(z["conv"])!=f["cv_heat"][k] or z["line"]!=-f["h2_line_net"][k]/s["rho"][k]:
            raise ValueError("Stored heat source mismatch")
    c = zones[0]
    if (a["rho"]!=c["rho"] or a["T_K"]!=c["T_K"] or a["u_face_cm_s"]!=c["u_outer"] or
            a["conv_erg_g_s"]!=f32(c["conv"]) or a["line_loss_erg_g_s"]!=-c["line"]):
        raise ValueError("Mismatched acoustic record")
    # Reconstruct the first-face pressure acceleration using the two
    # gas + turbulent pressures, then apply the profile storage rounding.
    area = 4*math.pi*s["r"][1]**2
    pressure = area*(c["pressure"]-zones[1]["pressure"])/dual_mass(s)
    if not f32(pressure)==a["pressure"]==f["mom_pressure"][0]:
        raise ValueError("First-face pressure acceleration mismatch")
    cs = a["cs_cm_s"]
    if f32(abs(s["u"][0]+s["u"][1])/2/c["cs"])!=f["cv_mach"][0]:
        raise ValueError("Inconsistent gas sound speed")
    if (cs is None)!=(f["cv_mach"][0]==0):
        raise ValueError("Missing or invented sound speed")
    powers = [z["conv"]*z["mass_g"] for z in zones]
    # L_conv is the average of inner and outer face power. The stored
    # heating gives their difference. Compare to the sum from the centre.
    outer = f["L_conv"][n-1]*L_SUN - powers[-1]/2
    net = math.fsum(powers)
    scale = math.fsum(map(abs,powers))+abs(outer)
    # The inner face has zero area. Use the actual central gas for a
    # dimensional comparison, with no threshold or imposed flux limit.
    flux = -powers[0]/area
    return dict(step=int(a["step"]),shells=n,pressure_acc=pressure,
                face_flux=flux,flux_over_rho_cs3=flux/(c["rho"]*c["cs"]**3),
                cs_relative=cs/c["cs"]-1 if cs is not None else None,
                centre_conv_erg_s=powers[0],adjacent_conv_erg_s=math.fsum(powers[1:]),
                outer_conv_erg_s=outer,conv_gap_over_gross=(net+outer)/scale if scale else None)


def verify(root,out):
    acoustic = list(numbers(out/"acoustics.csv"))
    first,last = (int(r["step"]) for r in (acoustic[0],acoustic[-1]))
    groups = groupby(numbers(out/"energy.csv"),lambda r:r["step"])
    frames = checkpoint_frames(root,first,last)
    old = shells = None
    for a,(k,rows),(f,record,s) in zip(acoustic,groups,frames,strict=True):
        zs = list(rows)
        if (k!=a["step"] or int(record["step"])!=k or float(record["t_s"])!=a["time_s"]
                or float(record["dt_s"])!=a["dt_s"] or shells not in (None,len(zs))):
            raise ValueError("Different steps or shell count")
        shells = len(zs)
        row = compare(a,zs,f,s)
        e = zs[0]["e"]
        yield dict(**row,mean_de_dt=(e-old)/a["dt_s"] if old is not None else None,
                   endpoint_de_dt=zs[0]["total"])
        old = e


if __name__=="__main__":
    rows = list(verify(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
