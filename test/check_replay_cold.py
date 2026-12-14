"""Verify a complete prefix of a replay that did not reach its last target.

python3 -B test/check_replay_cold.py FINE FINE_PIN_DIR COARSE_PIN_DIR TRIAL MANIFEST DIAGNOSTIC OUT
"""
from itertools import islice
import math
from pathlib import Path
import sys

from check_supported_history import START, STOP, BINS, sequence, targets, stamp, rows, save, read
from cloud_prefix import file_digest
from compare_cloud_states import shell_volume


def check(root, pin, coarse, trial, manifest, diagnostic, out):
    for line in manifest.read_text().splitlines():
        digest, name = line.split()
        if digest!=file_digest(trial/name):
            raise ValueError(f"Changed replay file {name}")
    ref = {int(r["step"]):r for r in rows(coarse/"solver.csv")}
    goals = targets(ref,START,STOP,BINS)
    start = stamp(ref[START],"time")
    _,_,initial = read(root/"ck"/f"ck_{START:09d}.h5",precise=True)
    r = initial["r"]
    trajectory = sequence(root,pin,trial,start,goals,r,every=True)
    next(trajectory)
    history = rows(trial/"sequence.csv")
    shells = rows(diagnostic/"shell.csv")
    faces = rows(diagnostic/"faces.csv")
    lines = rows(diagnostic/"lines.csv")
    floor = rows(diagnostic/"floor.csv")
    if len(faces)!=2*len(shells) or not history:
        raise ValueError("Missing shell or face")
    # Only completed checkpoints are used. No assumption that target 15
    # (or any later time) has been reached at the end of this prefix.
    records = []
    for (s,step,_),h,z,line,g,left,right in zip(islice(trajectory,len(history)),history,shells,
                                               lines,floor,faces[::2],faces[1::2],strict=True):
        j = int(z["zone"])-1
        t = s["T"]
        dm = s["rho"][j]*shell_volume(r[j],r[j+1])
        assert step==int(z["step"])==int(left["step"])==int(right["step"])
        assert stamp(z,"time")==stamp(h,"time") and float(z["dt_s"])==float(h["dt_s"])
        assert dm==float(z["mass_g"]) and dm>0
        assert int(line["step"])==step and line["zone"]==z["zone"] and float(line["rho"])==s["rho"][j]
        assert int(g["step"])==step
        gamma = [float(g[key]) for key in ("gamma_inner","gamma_shell","gamma_outer")]
        assert min(gamma)>=float(g["minimum_gamma"])
        assert (float(g["minimum_gamma"])<0.8)==(int(g["below"])>0)
        for i,(face,key) in enumerate(((left,"inner"),(right,"outer"))):
            assert float(face["gamma"])==(gamma[i]+gamma[i+1])/2
            assert abs(float(face["flux"])-float(g[key]))<=float(g["peak"])
        assert t[j-1:j+2]==[float(z[key]) for key in ("inner_K","T_K","outer_K")]
        def power(f,i):
            assert i==int(f["face"]) and r[i]==float(f["r_cm"]) and s["w"][i]==float(f["speed"])
            return 4*math.pi*r[i]*r[i]*float(f["flux"])
        inner,outer = power(left,j),power(right,j+1)
        assert (inner-outer)/dm==float(z["conv"])
        cold = min(range(len(t)),key=t.__getitem__)
        records.append(dict(step=step,goal=int(h["goal"]),time_s=h["time_s"],time_lo_s=h["time_lo_s"],
                            dt_s=h["dt_s"],centre_K=t[0],cold_shell=cold+1,min_K=t[cold],
                            zone=j+1,inner_heat=inner/dm,outer_heat=-outer/dm,
                            conv=z["conv"],other_before_lines=z["other_before_lines"]))
    save(out,records)


if __name__=="__main__":
    check(*map(Path,sys.argv[1:]))
