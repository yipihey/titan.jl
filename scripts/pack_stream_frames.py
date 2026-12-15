"""Build a read-only explorer run from verified coupled IR frames."""
import json
import math
from pathlib import Path
import struct
import sys
import tomllib
from tempfile import TemporaryDirectory

from pack_trial_frames import Trial, identity, profiles, rows, serve, sha, write


def pack(trial, frames, dest):
    contract = tomllib.loads((frames/"contract.toml").read_text())
    if contract["format"] != "titan-stream-restart-v1" or not contract["ray_rows"]:
        raise ValueError("Expected direct ray power rows")
    source = identity({k: contract[k] for k in ("solver","methods")})
    index = json.loads((frames/"frames.json").read_bytes())
    raw = (frames/"frames.f32").read_bytes()
    checked = rows(frames/"checked.csv")
    if len(index["frames"]) != len(checked)+1 or profiles.frame_size(index) != len(raw):
        raise ValueError("Incomplete frame export")
    names = [f[0] for f in index["fields"]]
    perf, solver, hashes = [], [], []
    for k, (r, c, check, restart) in enumerate(zip(rows(trial/"steps.csv"), rows(trial/"cost.csv"),
                                                   checked, rows(trial/"restart.csv"), strict=True), 1):
        bundle = trial/f"checkpoint-{k}"
        checkpoint = sha((bundle/"stream.h5").read_bytes())
        if (bundle/"sha256").read_text().strip() != checkpoint or restart["angular"] != check["angular"]:
            raise ValueError("Changed checkpoint")
        hashes.append(checkpoint)
        frame = index["frames"][k]
        s = dict(zip(index["scalars"], frame["s"], strict=True))
        if (any(int(x["step"]) != k for x in (r, c, check, restart)) or
                s["step"] != k or not 0 < float(c["time"]) < math.inf):
            raise ValueError("Different trial steps")
        for key, name in (("time","time_s"), ("time_lo","time_lo_s"), ("dt","dt_s")):
            if not float(r[key]) == float(check[key]) == s[name]:
                raise ValueError("Mismatched time")
        for key, name in (("raw","stream_emission"), ("escaped","stream_out"),
                          ("storage","stream_storage"), ("escaped","stream_fraction")):
            value = float(check[key])
            if name in ("stream_storage","stream_fraction"):
                value /= float(check["raw"])
            if value != s[name]:
                raise ValueError("Incorrect "+name)
        pos = frame["off"]+4*names.index("xH2")*frame["n"]
        if raw[pos:pos+4] != struct.pack("<f",float(check["centre_xH2"])):
            raise ValueError("Mismatched profile")
        perf.append(dict(step=k,t_s=r["time"],dt_s=r["dt"],wall_s=c["time"],mode="trbdf2",
                         newton_iters=r["niters"],err_est=r["err_est"],rej_newton=restart["newton_rejections"],
                         rej_err=restart["error_rejections"],rho_c=check["centre_rho"],T_c=check["centre_T"],
                         time_lo_s=r["time_lo"]))
        solver.append(dict(step=k,time_s=r["time"],dt_s=r["dt"],time_lo_s=r["time_lo"],mode="trbdf2",
                           newton=r["niters"],gmres=r["gmres"],error_estimate=r["err_est"],
                           rejected_newton=restart["newton_rejections"],rejected_error=restart["error_rejections"],
                           h2_transfers=restart["transfers"],h2_reuses=restart["reuses"]))
    stamp = dict(checkpoints=hashes, checked=sha((frames/"checked.csv").read_bytes()),
                 frame_data=sha(raw), steps=identity(solver), performance=identity(perf))
    cost_note = "First step includes compilation."
    if (trial/"resumed_at").exists():
        k = int((trial/"resumed_at").read_text())
        if not 0 < k < len(checked):
            raise ValueError("Unknown restart step")
        stamp["resumed_at"] = k
        cost_note = f"Resumed from step {k}. Steps 1 and {k+1} include compilation."
    details = dict(label="ABN02 · infrared characteristics", regular_sphere=True, transient_ir=True,
                   h2_cia=True, source_id=source, provenance_id=identity(stamp),
                   review="Experimental streaming trial from Run 63’s initial state. "
                          "Direct infrared power in energy rows. Imposed comparison clocks through 23, "
                          "adaptive thereafter. "+cost_note)
    with TemporaryDirectory() as tmp:
        files = Path(tmp)
        write(files/"perf.csv", perf)
        write(files/"solver.csv", solver)
        serve.join_steps(index, files/"solver.csv", serve.LEDGERS["solver.csv"])
        profiles.pack(Trial(frames,index,details,files/"perf.csv"),dest)
    profiles.inspect_snapshot(dest)


if __name__ == "__main__":
    pack(*map(Path,sys.argv[1:]))
