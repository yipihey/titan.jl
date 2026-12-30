"""Link high precision EOS probes to the published accelerations and checkpoints."""
import csv
import math
from pathlib import Path
import struct
import sys

from cloud_acoustics import dual_mass
from cloud_prefix import file_digest
from force_window import saved_frames
from profiles import checkpoint
from compare import rows


def check_parts(p):
    pl,pr,spacing,stored = (float(p[k]) for k in ("left","right","spacing","stored"))
    if not (pl>0 and pr>0 and math.ulp(pl)==spacing==math.ulp(pr)
            and (pl-pr)/spacing==stored and stored.is_integer()):
        raise ValueError("pressure quantization mismatch")
    parts = [float(p[key]) for key in ("density","temperature","chemistry","nuclear","other")]
    wide = float(p["wide"])
    # Independently rounded components and total plus the rounding of fsum.
    bound = math.fsum(math.ulp(v) for v in (*parts,wide))
    if not all(map(math.isfinite,(*parts,wide))) or abs(math.fsum(parts)-wide)>bound:
        raise ValueError("pressure decomposition mismatch")


def diagnostics(root):
    records=list(rows(Path(__file__).with_name("pressure_wave.csv")))
    cases=[(i,k) for i in (0,41,53,63,69) for k in (1,2,55,56,100,164)]
    if [(int(r["step"]),int(r["k"])) for r in records]!=cases:
        raise ValueError("missing or duplicate pressure sample")
    previous=None
    for (step,k),p in zip(cases,records):
        check_parts(p)
        if step!=previous:
            file,(r,rho)=checkpoint(root,step,233,("r","rho"))
            sha=file_digest(file)
            _,_,f=next(saved_frames(root,step,step))
            previous=step
        if p["sha"]!=sha:
            raise ValueError("changed input")
        m = dual_mass(dict(r=r,rho=rho),k)
        unit=4*math.pi*r[k]**2*float(p["spacing"])/m
        reported=f["mom_pressure"][k-1]
        if struct.pack("<f",unit*float(p["stored"]))!=struct.pack("<f",reported):
            raise ValueError("endpoint pressure force differs")
        g=-f["mom_gravity"][k-1]/unit
        if not 0<g<math.inf:
            raise ValueError("missing gravity")
        yield [step,k,g,*[float(p[key])/g for key in
            ("stored","wide","with_density_tail","rho_spacing","T_spacing")]]


if __name__=="__main__":
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("step shell gravity_units stored wide with_density_tail rho_spacing T_spacing".split())
    writer.writerows(diagnostics(Path(sys.argv[1])))
