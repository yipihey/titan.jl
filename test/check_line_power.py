"""Recover signed H₂ powers from archived fields using the exact checkpoint volumes."""
from math import fsum, isfinite
from pathlib import Path
import struct
import subprocess
import sys

from cloud_common_time import clock
from cloud_prefix import pinned_provenance, recorded_span
from cloud_spectrum import check, checkpoint
from compare_cloud_states import checkpoint_config, read, shell_volume
from compare_projection_window import records, save
from force_window import saved_frames

L_SUN = 3.828e33
R_SUN = 6.957e10


def recover(source, out):
    pin = source/"pin"
    start,stop = recorded_span(pin,1)
    pinned_provenance(source,pin/"prefix.sha256",range(start,stop+1))
    history = []
    reference = []
    frames = saved_frames(source,start,stop,precise=True)
    for (step,t,fields),row in zip(frames,records(pin/"diagnostics.csv"),strict=True):
        header,stamp,data = read(checkpoint(source,step),precise=True)
        cfg = checkpoint_config(header)
        check(cfg["mesh"]["geometry"]=="spherical" and cfg["mesh"]["inner_mass"]==0 and
              cfg["mesh"]["regular_centre"] and cfg["microphysics"]["include_h2_ali"],
              "Expected a full sphere with H₂ line transfer")
        check(stamp==t==clock(row) and float(row["step"])==step,"Unpaired line frame")
        r = data["r"]
        n = len(r)-1
        check(r[0]==0 and len(fields["h2_L"])==n,"Missing central or outer face")
        escape = float(row["h2_escape"])
        rounded, = struct.unpack("<f",struct.pack("<f",escape/L_SUN))
        check(rounded==fields["h2_L"][-1],"Boundary mismatch")
        p = []
        back = []
        for k,(a,b) in enumerate(zip(r[:-1],r[1:],strict=True)):
            volume = shell_volume(a,b)
            p.append(volume*fields["h2_line_net"][k])
            back.append(volume*fields["h2_absorbed"][k])
            check(isfinite(p[-1]) and isfinite(back[-1]),"Missing exchange")
            reference.append(dict(step=step,zone=k+1,outer_cm=b,power=p[-1],
                                  returned=back[-1],escape=escape))
        cooling = fsum(x for x in p if x>0)
        heating = -fsum(x for x in p if x<0)
        check(cooling>0,"Expected positive cooling in this comparison")
        half = next(i for i in range(1,n+1) if fsum(x for x in p[:i] if x>0)>=cooling/2)
        peak = p.index(max(p))+1
        history.append(dict(step=step,cooling=cooling,heating=heating,gas=fsum(p),
                            continuum_return=fsum(back),before_return=fsum(p+back),escape=escape,
                            gap=fsum([*p,-escape]),solver_closure=row["h2_closure"],
                            peak=peak,peak_share=max(p)/cooling,half=half,outer_rsun=r[half]/R_SUN))
    out.mkdir()
    save(out/"profiles.csv",reference)
    save(out/"power.csv",history)
    return stop


if __name__=="__main__":
    source,out = map(Path,sys.argv[1:3])
    stop = recover(source,out)
    if len(sys.argv)>3:
        from explorer_step_slice import serve_slice
        with serve_slice(source) as (_,base,_,_):
            subprocess.run(["node",Path(__file__).with_name("explorer_cooling.cjs"),
                            f"{base}&view=h2-power&step={stop}",out/"profiles.csv",sys.argv[3]],check=True)
