"""Pack a refined branch after checking native momentum, H2 and angular histories."""
import json
import math
from pathlib import Path
import struct
import sys
import tomllib

from build_mixed_replay import EXTRA, FACE_FIELDS, append_faces, finish_snapshot, ir_profiles
from check_core_motion import PARENT, evaluate, reference, verified
from check_core_lw import intervals as lw_intervals
from check_ir_coupled import fields
from check_lw_dose import clock, mixed_contract, rows
from check_scatter_window import digest
from pack_stream_frames import append_solver_step
from pack_trial_frames import identity, profiles, serve, sha

CORE = ("mass_solar","radius","velocity","radius_rate","accel","face_u")
IR = {k:v for k,v in EXTRA.items() if k.startswith("stream_")}
LW = ("shield","unshielded","direct")
TRACKS = ["core_"+k for k in CORE]+["ir_pair_depth","ir_mismatch","mix_lw_score","mix_ir_score",
           "lw_direct_max","lw_held_chem","lw_absorption_lag","lw_cold_lag"]
FACE_SPEED = "Outer face velocity in km/s, positive outward"
ION_FIELDS = {
    "trace": "Hydrogen nuclei required by the inferred H⁻ and H₂⁺, divided by all H nuclei. The gas inventory omits them. This measures a model inconsistency.",
    "charge": "Inferred (n(H₂⁺) − n(H⁻)) / n(e). Signed missing charge relative to the electron density. Positive values mean net positive ionic charge was omitted.",
}


def pack(folder,root,parts,dest,*,adaptive=False,inventories=None):
    source = reference(root)
    motion = evaluate(folder,parts,source,adaptive=adaptive)[1:]
    leg = folder/"original" if adaptive else folder/f"x{parts}"
    frames = folder/"profiles"/("x1" if adaptive else leg.name)
    audit = folder/"audit" if adaptive else folder/f"check-x{parts}"
    index = json.loads((frames/"frames.json").read_bytes())
    raw = (frames/"frames.f32").read_bytes()
    assert len(raw)==profiles.frame_size(index)
    contract = tomllib.loads((frames/"contract.toml").read_text())
    if adaptive:
        refinement = None
        assert contract==mixed_contract(200)[1]
        label = "ABN02 · adaptive core"
        note = (f"Adaptive continuation of the experimental mixed IR branch from checkpoint 291 "
                f"through {291+parts}. Reference solver timings. The whole-ray comparison "
                "matched these states. ")
    else:
        refinement = 291,folder/"ref",parts,PARENT
        assert contract==mixed_contract(291,folder/"ref",parts,restart=(200,PARENT))[1]
        label = f"ABN02 · core motion ×{parts}"
        note = (f"Time refinement of the experimental mixed IR branch from Run 66. The {parts} steps "
                "span only the original interval 291–292. ")
    reviews = verified(200,leg,frames,source[-1],refinement=refinement)
    keys = [k for k,_ in index["fields"]]
    lw_fields = {"lw_"+k:EXTRA["lw_"+k]+" Hot shells above 10,000 K extrapolate the shielding fit." for k in LW}
    extra = dict(IR,**FACE_FIELDS,u_outer=FACE_SPEED,**lw_fields)
    assert not set(keys).intersection(extra)
    tracks=TRACKS.copy()
    if inventories is not None:
        assert adaptive and len(inventories)==parts
        extra.update(("omitted_"+key,note) for key,note in ION_FIELDS.items())
        tracks.extend("central_omitted_"+key for key in ION_FIELDS)
    serve.extend_frames(index,tracks)
    perf,solver,binary = [],[],bytearray()
    stamps = rows(frames/"sources.csv")
    intervals = rows(audit/"intervals.csv")
    assert len(intervals)==2*parts
    entries = zip(index["frames"],motion,stamps,reviews,rows(leg/"steps.csv"),rows(leg/"cost.csv"),
                  rows(leg/"restart.csv"),rows(audit/"states.csv"),rows(audit/"history.csv"),strict=True)
    exposure = lw_intervals(folder,parts,adaptive=adaptive)
    for i,(entry,(score,cells)) in enumerate(zip(entries,exposure,strict=True)):
        frame,q,stamp,(record,faces),step,cost,restart,state,history = entry
        n = 292+i
        scalars = dict(zip(index["scalars"],frame["s"],strict=True))
        assert all(int(r["step"])==n for r in (q,stamp,record,step,cost,restart,state,history,scalars))
        assert frame["n"]==100 and clock(step)==(scalars["time_s"],scalars["time_lo_s"])
        assert float(step["dt"])==q["dt"]==scalars["dt_s"]
        assert q["T"]==scalars["T_c"]==float(state["centre_T"]) and q["rho"]==float(state["centre_rho"])
        assert stamp["checkpoint"]==state["checkpoint"] and float(cost["time"])>0
        assert stamp["angular"]==history["angular"]==restart["angular"]==state["angular"]
        assert history["pieces"]==restart["pieces"] and history["slabs"]==restart["slabs"]
        profile = leg/f"step-{n}.h5"
        assert digest(profile)==stamp["profile"]
        data = fields(profile,mixed=True)
        pos = frame["off"]
        frame["off"] = len(binary)
        binary.extend(raw[pos:pos+400*len(keys)])
        first = pos+400*keys.index("xH2")
        assert raw[first:first+400]==struct.pack("<100f",*data["xH2"])
        for _,values in zip(IR,ir_profiles(data),strict=True):
            payload = struct.pack("<100f",*values)
            assert all(math.isfinite(x) and (x or not v) for x,v in zip(struct.unpack("<100f",payload),values,strict=True))
            binary.extend(payload)
        append_faces(binary,raw,pos,keys,faces)
        assert [r["u_cm_s"] for r in faces]==data["u"][1:-1]
        binary.extend(struct.pack("<100f",*(u/1e5 for u in data["u"][1:])))
        assert score["step"]==n and score["dt"]==q["dt"]
        for key in LW:
            payload = struct.pack("<100f",*(r[key] for r in cells))
            assert all(math.isfinite(x) and (x or not r[key]) for x,r in zip(struct.unpack("<100f",payload),cells,strict=True))
            binary.extend(payload)
        stages = intervals[2*i:2*i+2]
        for stage,a in enumerate(stages,1):
            assert int(a["step"])==n and int(a["stage"])==stage and float(a["depth"])==data[f"{stage}/depth"]
        gap = max(abs(x-y)/(data["2/bath"]+y) for x,y in zip(data["2/scalar"],data["2/energy"],strict=True))
        assert gap==float(stages[1]["accumulated"])
        values = [q[k] for k in CORE]+[max(float(r["depth"]) for r in stages),gap,
            score["lw"],score["ir"],score["direct"],score["held"],score["absorption"],score["valid_held"]]
        if inventories is not None:
            ions=inventories[n]
            for key in ION_FIELDS:
                payload=struct.pack("<100f",*(r[key] for r in ions))
                assert all(math.isfinite(x) and (x or not r[key]) for x,r in zip(struct.unpack("<100f",payload),ions,strict=True))
                binary.extend(payload)
                values.append(ions[0][key])
        assert len(values)==len(tracks)
        frame["s"][-len(tracks):]=values
        append_solver_step(perf,solver,n,step,cost,state,restart)
    index["fields"].extend(extra.items())
    assert profiles.frame_size(index)==len(binary)
    stamp = dict(contract=contract,inputs=stamps,profiles=sha(binary),index=identity(index),perf=perf,solver=solver)
    details = dict(label=label,regular_sphere=True,h2_cia=True,transient_ir=True,
                   source_id=identity({k:contract[k] for k in ("solver","methods")}),provenance_id=identity(stamp),
                   review=note+"The first includes compilation. "
                          "Core tracks follow the mass inside face 1 at step 279. The active chemistry has "
                          "no stored molecular ions. Hot cells extrapolate LW shielding. Band absorption "
                          "uses continuum opacity. Direct energy exchange from LW dissociation is missing.")
    finish_snapshot(index,binary,details,perf,solver,dest)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected DATA CLOUD_ROOT PARTS NEW_OUT")
    pack(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),Path(sys.argv[4]))
