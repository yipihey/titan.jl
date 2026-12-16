"""Pack the two audited trajectories into a portable full-precision comparison."""
import base64
import gzip
import json
import math
from pathlib import Path
import struct
import sys
from check_ion_reversal import trace, inputs, uniform
from check_ion_dynamics import G, halo_mass

# The first two columns are supplied by the frame and cell indices.
COLUMNS=[
    ("u","Radial speed","cm/s","Outer face. Positive outward."),
    ("accel","Net acceleration","cm/s²","Change in face speed divided by the elapsed time."),
    ("support","Pressure plus gravity","cm/s²","Sum of the signed pressure and gravitational accelerations."),
    ("press","Gas pressure force","cm/s²","Difference of midpoint pressures times swept area per dual mass."),
    ("gravity","Gravity","cm/s²","Self gravity and the static dark matter halo."),
    ("viscosity","Viscosity","cm/s²","Difference of tensor tractions per dual mass."),
    ("radiation","Radiation force","cm/s²","Sum of opacity times flux divided by light speed."),
    ("T","Temperature","K","Gas temperature at the end of the step."),
    ("rho","Density","g/cm³","Shell mass divided by volume."),
    ("pressure","Gas pressure","erg/cm³","Gas pressure at the end of the step."),
    ("h2","H₂ fraction","fraction","Fraction of hydrogen nuclei bound in H₂."),
    ("mp","H₂⁺ fraction","fraction","Fraction of hydrogen nuclei bound in H₂⁺."),
    ("hm","H⁻ fraction","fraction","Fraction of hydrogen nuclei in H⁻."),
    ("e","Electron fraction","per H","Free electrons per hydrogen nucleus."),
    ("line","H₂ line loss","erg/s","Applied difference of outgoing and incoming shell power. Positive cools."),
    ("lw","Lyman–Werner energy","erg/cm³","Continuum group 3. Dissociation also depends on shielding."),
    ("ir","Infrared energy","erg/cm³","Continuum group 1. The separate H₂ line loss is counted once."),
    ("r","Radius","cm","Outer face of the Lagrangian shell. The first inner face is at zero."),
    ("m","Enclosed mass","g","Sum of fixed gas shell masses inside the face."),
]
FORCES=range(1,7)


def trajectory(path,N,args):
    chunks=[]
    halo=args[2]
    def visit(s,old,new,mass,field,held,power):
        for k,b in enumerate(new):
            a=old[k]
            r0,r=a["r"],b["r"]
            m=math.fsum(mass[:k+1])
            if k+1<len(new):
                dual=.5*(mass[k]+mass[k+1])
                area=(4*math.pi/3)*(r0*r0+r0*r+r*r)
                mid=(r+r0)/2
                gravity=-G*(m/r0/r+halo_mass(halo,mid)/mid**2)
                pressure=area*(.5*(a["pressure"]+b["pressure"])-
                               .5*(old[k+1]["pressure"]+new[k+1]["pressure"]))/dual
                visc=(b["hi"]-new[k+1]["lo"])/dual
                net=(b["u"]-a["u"])/s["dt"]
                forces=[net,pressure+gravity,pressure,gravity,visc,b["accel"]]
                if k==0:
                    assert visc==s["traction_accel"]
                    assert net==s["net_accel"] and pressure==s["pressure_accel"]
                    assert gravity==s["gravity_accel"] and b["accel"]==s["radiation_accel"]
            else:
                forces=[math.nan]*len(FORCES)
            values=[b["u"],*forces,b["T"],b["rho"],b["pressure"],b["h2"],b["mp"],b["hm"],
                    b["e"],held[k],field[3][k]["E"],field[1][k]["E"],r,m]
            assert len(values)==len(COLUMNS)
            chunks.append(values)
    steps,_,_=trace(path,N,uniform(N,6*N),*args,checkpoints=True,visitor=visit)
    # Store each field contiguously. Little endian throughout.
    raw=b"".join(struct.pack(f"<{len(column)}d",*column) for column in zip(*chunks))
    return dict(dt=steps[0]["dt"],count=len(steps),encoded=base64.b64encode(gzip.compress(
                raw,compresslevel=5,mtime=0)).decode("ascii"))


def render(folder,series,boundary,out):
    args=inputs(series,boundary)
    values=[trajectory(folder/f"full{N}",N,args) for N in (8,16)]
    template=Path(__file__).with_suffix(".html").read_text()
    out.write_text(template.replace("/*COLUMNS*/",json.dumps(COLUMNS,ensure_ascii=False))
                           .replace("/*TRIALS*/",json.dumps(values)))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected RUNS SERIES BOUNDARY REPLAY_HTML")
    render(*map(Path,sys.argv[1:]))
