"""Verify a mixed IR branch and build a read-only explorer snapshot."""
import argparse
import json
import math
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
import tomllib

from check_ir_coupled import C_LIGHT, fields
from check_lw_shielding import compare, mixed_contract
from check_lw_competition import checked as pair_summary
from check_scatter_window import clock, clock_after
from pack_stream_frames import append_solver_step, restart_steps
from pack_trial_frames import Trial, identity, profiles, serve, sha, write
from verification_csv import rows


EXTRA = {
    "stream_energy": "Group 1 angular excess including the transport correction at the endpoint, erg cm⁻³.",
    "stream_scalar": "Group 1 scalar excess above the bath including the low word, erg cm⁻³.",
    "stream_difference": "Scalar minus corrected angular energy, erg cm⁻³. Subtracted before Float32 export.",
    "stream_ray": "Mean uncorrected IR ray power through the outer face, erg s⁻¹. Positive outward.",
    "stream_lab": "Mean IR power from comoving flux and motion, erg s⁻¹. Subject to cancellation against the bath.",
    "stream_transport": "Mean IR power in the energy equation through the outer face, erg s⁻¹. Positive outward.",
    "lw_shield": "Multiplier on the LW forward rate from the inclusive outward H₂ column and thermal line width.",
    "lw_unshielded": "Forward LW rate per molecule times Δt before shielding. A frozen endpoint estimate, which can exceed one.",
    "lw_direct": "Forward LW rate per molecule times Δt after shielding, before the reverse reaction.",
    "lw_fraction_per_step": "Absolute net LW rate times Δt divided by n(H₂). Frozen endpoint estimate.",
}
TRACKS = ("lw_central_thermal", "lw_direct_max", "ir_pair_depth", "ir_mismatch",
          "mix_lw_score", "mix_ir_score", "mix_density_score")
PAIR_FIELDS = {
    "lw_column": "Outward H₂ column including the full current shell, cm⁻². The 2011 incident slab comparison reports factor-of-two agreement for 500 < T < 5000 K up to 10²⁰ cm⁻². Applying this fit to local thermal photons is unverified.",
    "h2_neutral_s": "Local relaxation time in seconds for the neutral three-body pair alone. Linearize at fixed temperature, equilibrium constant and collider coefficient, exchanging two H atoms per H₂. Excludes transport and other channels.",
}
PAIR_TRACKS = ("above_column", "central_loss_ratio", "central_implicit")
FACE_FIELDS = {
    "mom_mass_term": "−u (dM/dt) / M at the fixed outer face, cm s⁻². M is half the sum of the adjacent shell masses.",
    "mom_du_dt": "Eulerian velocity rate at the fixed outer face, cm s⁻². Includes the changing face mass. Outward positive. Calculated before Float32 export.",
}


def checked_faces(series, support, steps):
    from check_mixed_support import verified
    from check_ir_restart import compare as same_step
    path, source, boundary = support
    results = list(verified(200,source,path,tomllib.loads(boundary.read_text())))
    assert len(results) >= len(steps)
    for (record,faces),step in zip(results[:len(steps)],steps,strict=True):
        n = int(step["step"])
        assert record["step"] == n and len(faces) == 99
        bundle = f"checkpoint-{n}/stream.h5"
        if sha((series/bundle).read_bytes()) != sha((source/bundle).read_bytes()):
            # Overlapping restarts can have distinct HDF5 containers.
            same_step(series, source, n)
    return [faces for _,faces in results[:len(steps)]]


def append_faces(binary, raw, pos, keys, faces):
    for key in ("gravity","pressure","viscosity","radiation","advection","net"):
        start = pos+400*keys.index("mom_"+key)
        name = "momentum_per_mass" if key=="net" else key
        assert raw[start:start+396] == struct.pack("<99f",*(r[name] for r in faces))
        assert math.isnan(struct.unpack_from("<f",raw,start+396)[0])
    for key in FACE_FIELDS:
        payload = struct.pack("<99f", *(r[key.removeprefix("mom_")] for r in faces))
        assert all(map(math.isfinite,struct.unpack("<99f",payload)))
        binary.extend(payload)
        binary.extend(struct.pack("<f",math.nan))  # No exterior dual volume.


def ir_profiles(data):
    angular, scalar = data["2/energy"], data["2/scalar"]
    yield angular
    yield scalar
    yield [a-b for a,b in zip(scalar, angular, strict=True)]
    h, g = data["1/h"], data["2/h"]
    for key in ("power_c", "lab", "transport"):
        yield [C_LIGHT*((h*a+g*b)/(h+g)) for a,b in
               zip(data["1/"+key][1:], data["2/"+key][1:], strict=True)]


def profiles_at(data, samples, pairs):
    yield from ir_profiles(data)
    for key in ("shield", "unshielded", "direct", "net"):
        yield [abs(float(r[key])) for r in samples]
    if pairs:
        for key in ("column","neutral_s"):
            yield [float(r[key]) for r in pairs]


def joined_errors(prefix, qa):
    errors = rows(qa/"errors.csv")
    if prefix is None:
        return errors
    prev = prefix/"checked"
    states = rows(qa/"states.csv")
    older = rows(prev/"states.csv")
    cut = int(errors[0]["step"])
    assert int(older[-1]["step"]) >= cut-1
    for a,b in zip(older, states[:len(older)], strict=True):
        # A fresh restart can change container bytes. Compare the decoded
        # state summaries and angular digest in the replayed overlap.
        if int(a["step"]) >= cut:
            del a["checkpoint"], b["checkpoint"]
        assert a == b
    old = rows(prev/"errors.csv")
    overlap = [r for r in old if int(r["step"]) >= cut]
    assert overlap == errors[:len(overlap)]
    return [r for r in old if int(r["step"]) < cut] + errors


def add_response(index, audit, steps, scores):
    """Compare fixed-state effects, keeping unevaluated perturbations blank."""
    tracks = ("mix_h2_score", "lw_held_chem", "lw_held_heat", "lw_held_impulse", "lw_perturb_heat")
    serve.extend_frames(index, tracks)
    responses = iter(rows(audit/"response.csv"))
    first = int(rows(audit/"checked/errors.csv")[0]["step"])
    for frame,r,a,b in zip(index["frames"], steps, rows(audit/"native/exchange.csv"),
                           rows(audit/"checked/lw.csv"), strict=True):
        n = int(r["step"])
        assert all(int(x["step"]) == n and float(x["dt"]) == float(r["dt"]) for x in (a,b))
        e = scores.get(n)
        h2 = float(e["peak"]) if e and (e["family"],e["component"]) == ("x","2") else None
        held, heat, impulse = float(b["held"]), float(a["thermal"]), float(a["momentum"])
        perturbed = None
        if n >= first:
            prev, minus, plus = (next(responses) for _ in range(3))
            for name,x in zip(("previous","minus","plus"), (prev,minus,plus)):
                assert int(x["step"]) == n and float(x["dt"]) == float(r["dt"])
                assert x["change"] == name and float(x["tol"]) == 0.005
            assert float(prev["thermal"]) == heat and float(prev["momentum"]) == impulse
            # Independent forward products and differenced native rates round differently.
            assert math.isclose(float(prev["chemical"]),held,rel_tol=5e-14)
            perturbed = max(float(minus["thermal"]),float(plus["thermal"]))
        frame["s"][-len(tracks):] = [h2,held,heat,impulse,perturbed]
    assert next(responses,None) is None


def pack(series, frames, audit, dest, prefix_audit=None, competition=None, support=None):
    start, contract = mixed_contract(200)
    names = ("frames.json", "frames.f32", "contract.toml", "checked.csv")
    hashes = [dict(name=k, sha256=sha((frames/k).read_bytes())) for k in names]
    assert hashes == rows(frames/"files.csv")
    assert tomllib.loads((frames/"contract.toml").read_text()) == contract
    index = json.loads((frames/"frames.json").read_bytes())
    raw = (frames/"frames.f32").read_bytes()
    assert profiles.frame_size(index) == len(raw)
    keys = [f[0] for f in index["fields"]]
    extra = EXTRA.copy()
    if competition:
        extra.update(PAIR_FIELDS)
    assert not set(keys).intersection(extra)
    steps = rows(series/"steps.csv")
    if support:
        assert not set(keys).intersection(FACE_FIELDS)
        faces = checked_faces(series,support,steps)
    qa, native = audit/"checked", audit/"native"
    shells = rows(native/"shells.csv")
    pairs = []
    if competition:
        pairs = rows(competition/"pairs.csv")
        assert len(pairs)==len(shells)
        for a,b in zip(pairs,shells,strict=True):
            assert all(a[k]==b[k] for k in ("step","k","dt","shield"))
        summary = pair_summary(200,series,competition/"pairs.csv")
        assert [{k:str(v) for k,v in r.items()} for r in summary]==rows(competition/"summary.csv")
    # Recompute the column, forward rates and local thermal field from the checkpoints.
    thermal = list(compare(series, native))
    assert [{k:str(v) for k,v in r.items()} for r in thermal] == rows(qa/"shielding.csv")
    errors = [r for r in joined_errors(prefix_audit, qa) if int(r["accepted"])]
    scores = {int(r["step"]):r for r in errors}
    assert len(errors) == len(scores) and scores.keys() <= {int(r["step"]) for r in steps}
    stages = rows(qa/"intervals.csv")
    assert len(stages) == 2*len(steps)
    previous = start.time, start.time_lo
    binary = bytearray()
    perf, solver = [], []
    serve.extend_frames(index, TRACKS)
    combined = zip(index["frames"], steps, rows(series/"cost.csv"), rows(series/"restart.csv"),
                   rows(frames/"checked.csv"), rows(qa/"states.csv"), rows(qa/"history.csv"),
                   thermal, strict=True)
    for j,(frame,r,c,restart,check,state,history,t) in enumerate(combined):
        n = j+201
        s = dict(zip(index["scalars"], frame["s"], strict=True))
        assert frame["n"] == 100 and s["step"] == n and 0 < float(c["time"]) < math.inf
        assert all(int(x["step"]) == n for x in (r,c,restart,check,state,history,t))
        dt = float(r["dt"])
        assert dt == float(check["dt"]) == float(state["dt"]) == s["dt_s"]
        previous = clock_after(previous, dt)
        assert previous == clock(r) == clock(check) == (s["time_s"], s["time_lo_s"])
        assert previous == (float(state["time"]), float(state["low"]))
        assert float(state["centre_T"]) == float(check["centre_T"]) == s["T_c"] == t["T"]
        assert float(state["centre_rho"]) == float(check["centre_rho"])
        assert restart["angular"] == history["angular"] == state["angular"] == check["angular"]
        assert history["pieces"] == restart["pieces"] and history["slabs"] == restart["slabs"]
        bundle, path = series/f"checkpoint-{n}", series/f"step-{n}.h5"
        assert sha((bundle/"stream.h5").read_bytes()) == state["checkpoint"] == check["checkpoint"]
        assert sha(path.read_bytes()) == check["profile"]
        data = fields(path, mixed=True)
        pos = frame["off"]
        frame["off"] = len(binary)
        binary.extend(raw[pos:pos+400*len(keys)])
        x = pos+400*keys.index("xH2")
        assert raw[x:x+400] == struct.pack("<100f", *data["xH2"])
        assert data["xH2"][0] == float(state["centre_h2"]) == float(check["centre_xH2"])
        samples = shells[100*j:100*(j+1)]
        for name, values in zip(extra, profiles_at(data,samples,pairs[100*j:100*(j+1)]), strict=True):
            payload = struct.pack("<100f", *values)
            assert all(math.isfinite(b) and (a == 0 or b != 0)
                       for a,b in zip(values,struct.unpack("<100f",payload),strict=True)), (n,name)
            binary.extend(payload)
        if support:
            append_faces(binary,raw,pos,keys,faces[j])
        a,b = stages[2*j:2*j+2]
        for i,row in enumerate((a,b),1):
            assert (int(row["step"]),int(row["stage"])) == (n,i)
            assert float(row["depth"]) == data[f"{i}/depth"]
        gap = max(abs(x-y)/(data["2/bath"]+y) for x,y in
                  zip(data["2/scalar"], data["2/energy"], strict=True))
        assert gap == float(b["accumulated"])
        values = [t["over_planck"], max(float(r["direct"]) for r in samples),
                  max(float(a["depth"]),float(b["depth"])), gap]
        e = scores.get(n)
        if e:
            assert float(e["dt"]) == dt and float(e["peak"]) == float(r["err_est"])
            values.extend([float(e["LW"]),float(e["IR"]),float(e["peak"]) if e["family"]=="rho" else None])
        frame["s"][-len(TRACKS):] = values+[None]*(len(TRACKS)-len(values))
        append_solver_step(perf, solver, n, r, c, check, restart)
    if (audit/"response.csv").is_file():
        add_response(index, audit, steps, scores)
    if competition:
        serve.extend_frames(index,["lw_"+k for k in PAIR_TRACKS])
        for frame,r,t in zip(index["frames"],summary,thermal,strict=True):
            assert r["step"]==t["step"] and r["column"]==t["column"]
            frame["s"][-len(PAIR_TRACKS):]=[r[k] for k in PAIR_TRACKS]
    index["fields"].extend(extra.items())
    if support:
        index["fields"].extend(FACE_FIELDS.items())
    assert profiles.frame_size(index) == len(binary)
    starts = [201]+[k+1 for k in restart_steps(series,200+len(steps))]
    stamp = dict(contract=contract, files=hashes, starts=starts, perf=perf, solver=solver,
                 profiles=sha(binary), index=identity(index), scores=scores)
    details = dict(label="ABN02 · adaptive IR", regular_sphere=True, h2_cia=True, transient_ir=True,
                   source_id=identity({k:contract[k] for k in ("solver","methods")}),
                   provenance_id=identity(stamp),
                   review=f"Experimental branch from Run 66 at step 200. Steps 201–{200+len(steps)}. "
                          "Compare by physical clock. Steps "+", ".join(map(str,starts))+
                          " include compilation. LW shielding affects chemistry. Direct photon and gas "
                          "energy exchange for this reaction remains missing.")
    finish_snapshot(index,binary,details,perf,solver,dest)


def finish_snapshot(index,binary,details,perf,solver,dest):
    with TemporaryDirectory() as tmp:
        files = Path(tmp)
        write(files/"perf.csv", perf)
        write(files/"solver.csv", solver)
        serve.join_steps(index, files/"solver.csv", serve.LEDGERS["solver.csv"])
        export = files/"export"
        export.mkdir()
        (export/"frames.json").write_text(json.dumps(index,allow_nan=False))
        (export/"frames.f32").write_bytes(binary)
        profiles.pack(Trial(export,index,details,files/"perf.csv"),dest)
    profiles.inspect_snapshot(dest)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix-audit",type=Path)
    parser.add_argument("--competition",type=Path)
    parser.add_argument("--support",type=Path,nargs=3,metavar=("TABLES","SERIES","BOUNDARY"))
    for key in ("series","frames","audit","dest"):
        parser.add_argument(key,type=Path)
    pack(**vars(parser.parse_args()))
