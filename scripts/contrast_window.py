"""Bracket a pilot time in other runs without interpolating the coupled state."""
import csv
import json
import math
from pathlib import Path
import struct
import sys
import tomllib

from compare_cloud_states import read
from force_window import saved_frames


def sample(run,last):
    cfg = tomllib.loads((run/"config.toml").read_text())
    if not (cfg["mesh"]["regular_centre"] and cfg["convection"]["enabled"]):
        raise ValueError("Expected a regular centre with convection")
    alpha = cfg["convection"]["alpha_mlt"]
    source = json.loads((run/"provenance.json").read_text())["git"]
    if last > tomllib.loads((run/"latest.toml").read_text())["step"]:
        raise ValueError("Requested unpublished data")
    for i,t,f in saved_frames(run,1,last):
        peak = max(range(len(f["logrho"])),key=f["logrho"].__getitem__)
        # Sup is averaged with a zero at the origin. Restore the first
        # interface before applying alpha/2 and the mean expansion.
        drive = alpha*f["cv_sup"][0]*sum(f["cv_delta"][:2])/2
        yield dict(run=run.name,source=source,alpha_t=cfg["convection"]["alpha_t"],
                   step=i,time_s=t,T_c=10**f["logT"][0],rho_c=10**f["logrho"][0],
                   peak=peak+1,T_peak=10**f["logT"][peak],rho_peak=10**f["logrho"][peak],
                   speed_sum=2e5*f["cv_w"][0],drive=drive,heat=f["cv_heat"][0])


def confirmed(run,row,target):
    """Resolve close density peaks and check the central face against Float64."""
    _,clock,s = read(run/"ck"/f"ck_{row['step']:09d}.h5")
    j = s["rho"].index(max(s["rho"]))
    def f32(x):
        return struct.unpack("<f",struct.pack("<f",x))[0]
    if (clock!=row["time_s"] or row["peak"]!=j+1 or
            row["speed_sum"]!=2e5*f32((s["w"][0]+s["w"][1])/2e5)):
        raise ValueError("Inconsistent peak, clock or central speed")
    for k,key in ((0,"c"),(j,"peak")):
        for field in ("T","rho"):
            value = s[field][k]
            if row[f"{field}_{key}"] != 10**f32(math.log10(value)):
                raise ValueError("Frame and checkpoint disagree")
            row[f"{field}_{key}"] = value
    return dict(row,w_c=s["w"][0],w_face=s["w"][1],offset_s=clock-target)


def window(face,step,base,*others):
    cfg = tomllib.loads((base/"config.toml").read_text())
    boundary = (base/"boundary.toml").read_bytes()
    initial = read(base/"ck/ck_000000000.h5")[1:]
    with face.open() as file:
        reference = list(csv.DictReader(file))
    data = list(sample(base,len(reference)))
    for r,s in zip(data,reference,strict=True):
        # Two rounded delta values, a mean and one rounded sup. The
        # reconstruction is linear and delta has the same sign on both sides.
        if r["time_s"]!=float(s["time_s"]) or r["step"]!=float(s["step"]) or not math.isclose(
                r["drive"],float(s["drive"]),rel_tol=4*2**-24):
            raise ValueError("Pilot reconstruction mismatch")
    if not 1 <= step <= len(data):
        raise ValueError("Reference index outside pilot")
    target = data[step-1]["time_s"]
    yield confirmed(base,data[step-1],target)
    for run in others:
        c = tomllib.loads((run/"config.toml").read_text())
        c["convection"]["alpha_t"] = cfg["convection"]["alpha_t"]
        if c != cfg or (run/"boundary.toml").read_bytes()!=boundary or (
                read(run/"ck/ck_000000000.h5")[1:] != initial):
            raise ValueError(f"Unmatched initial profiles, boundary or settings in {run}")
        # Stop after the first sample reaching the target. A newer published
        # suffix must leave the comparison reproducible.
        last = tomllib.loads((run/"latest.toml").read_text())["step"]
        previous = None
        for r in sample(run,last):
            if previous and previous["time_s"] >= r["time_s"]:
                raise ValueError("Unordered history")
            if r["time_s"] >= target:
                if r["time_s"] > target:
                    if not previous:
                        raise ValueError("Missing left endpoint")
                    yield confirmed(run,previous,target)
                yield confirmed(run,r,target)
                break
            previous = r
        else:
            raise ValueError(f"No bracket yet in {run}")


if __name__ == "__main__":
    data = list(window(Path(sys.argv[1]),int(sys.argv[2]),*map(Path,sys.argv[3:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=list(data[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
