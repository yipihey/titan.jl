"""Check equal-time profiles on adaptive and subdivided Run 66 trials.

Read the native states independently of the Julia angular and restart audit.
Compare successive differences. No Richardson extrapolation is assumed.
"""
import math
from pathlib import Path
import sys

from check_stream_lw_stage import native, rows, save
from compare_cloud_states import shell_volume
from cloud_prefix import clock_after


def levels(paths):
    assert 2<=len(paths)<=3
    return ((1<<i,path) for i,path in enumerate(paths))


def profiles(audit, paths):
    centres = rows(audit/"centres.csv")
    checked = rows(audit/"checked.csv")
    bands = rows(audit/"band.csv")
    states = []
    for n,directory in levels(paths):
        mode = f"split{n}"
        run, = (r for r in checked if r["mode"]==mode)
        line = [r for r in centres if r["mode"]==mode]
        assert len(line)==int(run["n"])==n
        last = line[-1]
        k = int(last["step"])
        config,clock,s = native(directory,k)
        if n==1:
            baseline = config,clock,s["r"],int(run["step"])
            duration = float(last["dt"])
        assert (config,clock,s["r"],k-n+1)==baseline
        assert clock==(float(last["time"]),float(last["time_lo"]))
        assert all(float(r["dt"])==duration/n for r in line)
        assert all(float(last[col])==s[field][0] for col,field in
                   (("T","T"),("rho","rho"),("xH2","x_chem_2"),("E","E_3")))
        band, = (r for r in bands if r["mode"]==mode and int(r["step"])==k)
        assert max(s["E_3"])==float(band["peak"]) and min(s["E_3"])>=0
        assert len(s["r"])==len(s["F_3"])==len(s["E_3"])+1 and s["r"][0]==0
        states.append(s)
    return states


def comparison(states):
    radii = states[0]["r"]
    volumes = [shell_volume(a,b) for a,b in zip(radii[:-1],radii[1:],strict=True)]
    records = []
    for field in ("T","rho","x_chem_2","E_3","F_3"):
        prev = None
        for n,(coarse,fine) in enumerate(zip(states[:-1],states[1:],strict=True)):
            a,b = coarse[field],fine[field]
            diff = [abs(x-y) for x,y in zip(a,b,strict=True)]
            k = max(range(len(diff)),key=diff.__getitem__)
            norm = max(map(abs,b))
            assert norm>0 and len(diff)==len(volumes)+(field=="F_3")
            delta = diff[k]
            volume_ratio = None
            if field=="E_3":
                def energy(x):
                    return math.fsum(v*y for v,y in zip(volumes,x,strict=True))
                volume_ratio = energy(diff)/energy(b)
            records.append(dict(field=field,coarse=2**n,fine=2**(n+1),
                                index=k+1,r_cm=radii[k if field=="F_3" else k+1],
                                coarse_value=a[k],fine_value=b[k],max_abs=delta,
                                over_fine_peak=delta/norm,volume_ratio=volume_ratio,
                                ratio_to_previous=delta/prev if prev else None))
            prev = delta
    return records


def coincidences(audit, paths, reference, *, adaptive=False):
    """Match native solutions by both clock words, without time interpolation."""
    frames = rows(reference/"checked.csv")
    flux = {int(r["step"]):r for r in rows(reference/"lw/history.csv")}
    def clock(row):
        return float(row["time"]),float(row["time_lo"])
    times = {clock(r):r for r in frames}
    assert len(times)==len(frames)
    records = []
    centres = rows(audit/"centres.csv")
    if adaptive:
        assert len(paths)==1
    for n,directory in ([(None,paths[0])] if adaptive else levels(paths)):
        mode = "adaptive" if adaptive else f"split{n}"
        line = [r for r in centres if r["mode"]==mode]
        assert line and (adaptive or len(line)==n) and clock(line[-1]) in times
        start = int(line[0]["step"])
        previous = clock(next(x for x in frames if int(x["step"])==start-1))
        for data, centre in zip(rows(directory/"steps.csv"),line,strict=True):
            assert all(data[key]==centre[key] for key in ("step","time","time_lo","dt"))
            assert clock_after(previous,float(centre["dt"]))==clock(centre)>previous
            previous = clock(centre)
        for i,r in enumerate(line):
            if clock(r) not in times:
                continue
            ref = times[clock(r)]
            k,j = int(ref["step"]),int(r["step"])
            cfg,t,a = native(reference,k)
            other,s,b = native(directory,j)
            assert cfg==other and t==s==clock(r) and a["r"]==b["r"]
            assert (a["rho"][0],a["T"][0])==(float(ref["centre_rho"]),float(ref["centre_T"]))
            assert b["E_3"][0]==float(r["E"]) and a["E_3"][0]>0
            first = i==0 and j==k and float(r["dt"])==float(ref["dt"])
            area = 4*math.pi*a["r"][1]*a["r"][1]
            assert area*a["F_3"][1]==float(flux[k]["flux_erg_s"])
            assert area*b["F_3"][1]==float(r["measured"])
            # Use the original solution as the denominator throughout.
            delta = {d["field"]:d for d in comparison([b,a])}
            e = delta["E_3"]
            records.append(dict(reference=k,subdivisions=n,trial=j,
                first_interval=first,original_centre_E=a["E_3"][0],trial_centre_E=b["E_3"][0],
                T_K=delta["T"]["max_abs"],hydrogen=delta["x_chem_2"]["max_abs"],
                E_max_abs=e["max_abs"],zone=e["index"],over_reference_peak=e["over_fine_peak"],
                volume_ratio=e["volume_ratio"],original_flux=flux[k]["flux_erg_s"],
                original_required=flux[k]["target_erg_s"],trial_flux=r["measured"],
                trial_required=r["required"]))
            if adaptive:
                records[-1].update(rho_rel=max(abs(y-x)/x for x,y in zip(a["rho"],b["rho"],strict=True)),
                                   T_zone=delta["T"]["index"],H2_zone=delta["x_chem_2"]["index"])
    return records


def audit_profiles(audit, paths, out):
    states = profiles(audit,paths)
    changes = comparison(states)
    pairs = [r for r in rows(audit/"matched.csv") if r["mode"] in ("split2","split4")]
    for result,(n,_) in zip(pairs,list(levels(paths))[1:],strict=True):
        assert result["mode"]==f"split{n}" and result["reference"]==f"split{n//2}"
        for field,key in (("T","T_K"),("x_chem_2","hydrogen"),("E_3","LW_delta")):
            row, = (d for d in changes if d["fine"]==n and d["field"]==field)
            assert row["max_abs"]==float(result[key])
    save(out,changes)


if __name__=="__main__" and sys.argv[1:2]==["--adaptive"]:
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Enable assertions and supply --adaptive AUDIT LEG REFERENCE MATCHES")
    audit,trial,reference,out=map(Path,sys.argv[2:])
    matches=coincidences(audit,[trial],reference,adaptive=True)
    final,=rows(audit/"matched.csv")
    assert final["mode"]=="adaptive" and final["reference"]=="original"
    for col in ("T_K","hydrogen","rho_rel"):
        assert matches[-1][col]==float(final[col])
    save(out,matches)
elif __name__=="__main__":
    if not __debug__ or len(sys.argv) not in (6,8):
        raise SystemExit("Enable assertions and supply AUDIT FULL HALF QUARTER|- OUTPUT [REFERENCE MATCHES]")
    audit = Path(sys.argv[1])
    paths = list(map(Path,sys.argv[2:4] if sys.argv[4]=="-" else sys.argv[2:5]))
    audit_profiles(audit,paths,Path(sys.argv[5]))
    if len(sys.argv)==8:
        save(Path(sys.argv[7]),coincidences(audit,paths,Path(sys.argv[6])))
