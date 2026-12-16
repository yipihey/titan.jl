"""Independently reconstruct packed IR profiles and histories from the two stage integrals."""
import csv
import gzip
import json
import math
from pathlib import Path
import struct
import sys

from check_ir_coupled import C_LIGHT, Emission, fields, rows, shell_volume, stage
import explorer_profiles as profiles


def check_band(lw, destination, index, raw, frames, trial):
    from lw_budget import shares
    fields_list = [name for name,_ in index["fields"]]
    def decode(frame):
        return {name:struct.unpack_from("<100f",raw,frame["off"]+400*j)
                for j,name in enumerate(fields_list)}
    def f32(x):
        return struct.unpack("<f",struct.pack("<f",x))[0]
    by_step = {}
    radius = fields(trial/"step-1.h5")["r"]
    source = lw/"faces.csv"
    with (source.open() if source.exists() else gzip.open(lw/"faces.csv.gz","rt")) as stream:
        for r in csv.DictReader(stream):
            k,face = int(r["step"]),int(r["face"])
            assert 1<=k<len(frames) and 2<=face<=100
            assert face not in by_step.setdefault(k,{})
            by_step[k][face] = {name:float(value) for name,value in r.items()}
    summary = []
    for k,frame in enumerate(frames):
        data = decode(frame)
        s = dict(zip(index["scalars"],frame["s"],strict=True))
        actual = by_step.get(k,{})
        vals = ("lw_power","lw_required","lw_relative","lw_flux_ratio")
        ratios,errors,powers = {},{},{}
        for face in range(2,102):
            j = face-2
            if face not in actual:
                assert all(math.isnan(data[field][j]) for field in vals)
                continue
            r = actual[face]
            assert 0<=r["tau"]<=.1 and abs(r["h"])<=1
            left,right = r["left"],r["right"]
            for cell,e in ((j,left),(j+1,right)):
                if e>0:
                    assert data["logE_3"][cell]==f32(math.log10(e))
                else:
                    assert e==0 and math.isnan(data["logE_3"][cell])
            area = r["area"]
            assert area==4*math.pi*radius[j+1]*radius[j+1]
            required = C_LIGHT*(r["h"]*(left if r["h"]>=0 else right))-r["bath"]
            assert required==r["target"]
            assert data["lw_required"][j]==f32(area*required)
            assert data["lw_power"][j]==f32(area*r["flux"])
            if face-1 in actual:
                inner = actual[face-1]
                # The older group luminosity field averages two faces in solar units.
                mean = .5*(inner["area"]*inner["flux"]/3.828e33+area*r["flux"]/3.828e33)
                assert data["L_3"][j]==f32(mean)
            bound = C_LIGHT*max(left,right)
            if bound:
                ratios[face] = abs(r["flux"]+r["bath"])/bound
                assert data["lw_flux_ratio"][j]==f32(ratios[face])
            else:
                assert math.isnan(data["lw_flux_ratio"][j])
            errors[face] = r["relative"]
            powers[face] = abs(area*r["gap"])
            assert data["lw_relative"][j]==f32(errors[face])
        assert s["lw_face_count"]==(len(actual) if k else None)
        for key,values in (("ratio",ratios),("gap",powers),("relative",errors)):
            assert s["lw_peak_"+key]==max(values.values(),default=None)
        if k:
            summary.append(dict(step=k,faces=len(actual),above_one=sum(x>1 for x in ratios.values()),
                peak_ratio=s["lw_peak_ratio"],ratio_face=max(ratios,key=ratios.get,default=None),
                peak_gap=s["lw_peak_gap"],gap_face=max(powers,key=powers.get,default=None),
                **shares(data,3)))
    with destination.open("x") as stream:
        writer = csv.DictWriter(stream,fieldnames=summary[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)
    print(sum(x["faces"] for x in summary),"LW faces,",sum(x["above_one"] for x in summary),"above one")


def check(trial, view, lw=None, destination=None):
    _, stride = profiles.inspect_snapshot(view)
    raw = profiles.frame_delta(profiles.interleave(gzip.decompress((view/profiles.BINARY).read_bytes())),
                               stride, decode=True)
    index = json.loads((view/"frames.json").read_bytes())
    names = [field[0] for field in index["fields"]]
    source = Emission(100)
    old, angular = [0.]*100, [0.]*100
    escaped, emitted, errors = [], [], []
    adjusted, lines = [], []
    frames = index["frames"]
    assert len(frames) > 1
    budget_keys = {"stream_lab_imbalance","stream_boundary_shift","imbalance","h2_escaped_erg"}
    budget_present = "stream_boundary_shift" in index["scalars"]
    transport = "ir_first_gap" in index["scalars"]
    if transport:
        if lw:
            coverage = rows(lw/"coverage.csv")
            assert len(coverage)==len(frames)-1
        initial = dict(zip(index["scalars"],frames[0]["s"],strict=True))
        assert all(v is None for k,v in initial.items() if k.startswith(("ir_first_","ir_end_","lw_inner_")))
    if budget_present:
        initial = dict(zip(index["scalars"],frames[0]["s"],strict=True))
        assert all(initial[key] is None for key in budget_keys)
    if lw:
        check_band(lw,destination,index,raw,frames,trial)
    for k, (frame, row) in enumerate(zip(frames[1:], rows(trial/"steps.csv"), strict=True), 1):
        assert k == int(row["step"]) and frame["n"] == frames[0]["n"] == 100
        data = fields(trial/f"step-{k}.h5")
        r = data["r"]
        vol = [shell_volume(a,b) for a,b in zip(r[:-1],r[1:],strict=True)]
        shift = []
        s = dict(zip(index["scalars"],frame["s"],strict=True))
        for i in (1,2):
            old, angular, budget = stage(data,i,row,old,angular,vol,data["1/bath"],source,True)
            if transport:
                prefix = "ir_first_" if i==1 else "ir_end_"
                gaps = [abs(a-b)/(data[f"{i}/bath"]+b) for a,b in zip(old,angular,strict=True)]
                assert max(gaps)==s[prefix+"gap"] and gaps.index(max(gaps))+1==s[prefix+"zone"]
                assert budget["depth"]==s[prefix+"depth"]
            escaped.append(budget["ray"])
            emitted.append(budget["raw"])
            errors.append(budget["shell"])
            shift.append(budget["ray"] - budget["lab"])
        # The standard Titan ledger uses reconstructed lab power.
        # Replace that boundary contribution with the one in the energy row.
        adjusted.append(abs(math.fsum([float(row["imbalance"]), *shift])))
        lines.append(float(row["escaped_erg"]))
        values = {"energy":angular, "scalar":old,
                  "difference":[x-y for x,y in zip(old,angular,strict=True)]}
        h1,h2 = data["1/h"],data["2/h"]
        for i in ("1/","2/"):
            data[i+"source"] = [q-chi*j for q,chi,j in zip(data[i+"q"], data[i+"χ"],
                                                           data[i+"average"], strict=True)]
        for name,key in (("ray","power_c"),("lab","lab"),("source","source")):
            start = 0 if name == "source" else 1
            values[name] = [C_LIGHT*((h1*x+h2*y)/(h1+h2)) for x,y in
                            zip(data["1/"+key][start:],data["2/"+key][start:],strict=True)]
        for name, array in values.items():
            offset = 400*names.index("stream_"+name)
            start = frame["off"]+offset
            assert raw[start:start+400] == struct.pack("<100f",*array), (k,name)
            if k == 1:
                assert all(map(math.isnan,struct.unpack_from("<100f",raw,frames[0]["off"]+offset)))
        signed = math.fsum(emitted)
        out = math.fsum(escaped)
        storage = math.fsum(v*abs(d) for v,d in zip(vol,values["difference"],strict=True))
        assert s["step"] == k
        if transport and lw:
            c = coverage[k-1]
            assert int(c["step"])==k and float(c["tau"])==s["lw_inner_depth"]
            assert float(c["weight"])==s["lw_inner_weight"]
        if budget_present:
            raw_balance = float(row["imbalance"])
            assert s["stream_lab_imbalance"]==raw_balance
            assert s["stream_boundary_shift"]==math.fsum(shift)
            assert s["imbalance"]==math.fsum([raw_balance,*shift])
            assert s["h2_escaped_erg"]==lines[-1]
        for name,value in (("emission",signed),("out",out),("fraction",out/signed),
                           ("storage",storage/signed)):
            # Julia uses pairwise volume sums and sequential addition of step integrals.
            assert math.isclose(value,s["stream_"+name],rel_tol=(2*k+100)*math.ulp(1.)), (k,name)
    histories = 4+(6 if transport else 0)+(2 if transport and lw else 0)
    print(f"{k} steps, {600*k} profile samples, {histories*k} histories, max shell defect {max(errors):.4g}")
    print(f"Sum of absolute adjusted step imbalances / H2 escape {math.fsum(adjusted)/math.fsum(lines):.6g}")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) not in (3,5):
        raise SystemExit("Enable assertions and supply TRIAL VIEW [LW OUT_CSV]")
    check(*map(Path,sys.argv[1:]))
