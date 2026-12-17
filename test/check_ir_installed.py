"""Check the packaged prototype comparison, a cold build and a managed restart."""
import json
from pathlib import Path
import subprocess
import sys
import tomllib

from cloud_prefix import file_digest, clock_after
from compare_cloud_states import read, checkpoint_config, compare
from compare_projection_window import records
from refinement_cost import stamp


def check(root):
    for method in ("constant","shape"):
        a = root/method/"free"
        b = root/"cached"/method
        f = "trial-500.h5"
        cfg, t, _ = read(a/f,precise=True)
        updated, epoch, _ = read(b/f,precise=True)
        wanted = checkpoint_config(cfg)
        assert "reconstruct_ir" not in wanted["radiation"]
        if method=="shape":
            wanted["radiation"]["reconstruct_ir"]=True
        assert t==epoch and checkpoint_config(updated)==wanted
        for dataset in ("/state","/meta"):
            subprocess.run(["h5diff","-q",a/f,b/f,dataset,dataset],check=True)
        for csv in ("radiation.csv","sequence.csv"):
            assert (a/csv).read_bytes()==(b/csv).read_bytes()
    # Keep the failed comparison visible. This trial stopped on the
    # original constant profile, before testing the reconstructed option.
    baseline=root/"constant/free"
    cold=root/"integrated/constant"
    assert (baseline/"sequence.csv").read_bytes()==(cold/"sequence.csv").read_bytes()
    delta = {r["field"]:r for r in compare(baseline/f,cold/f) if r["changed"]}
    assert set(delta)=={"F","F_3"}
    print("Uncached LW flux differences",delta["F_3"]["changed"],delta["F_3"]["max_abs"])

    cli=root/"cli"
    def toml(name):
        return tomllib.loads((cli/name).read_text())
    assert json.loads((cli/"provenance.json").read_text())["git"]=="38fccc25dcdc53e7c8a3b9dd99b9bcdfe6c7d646"
    assert not (cli/"changes.patch").stat().st_size
    assert [json.loads(line)["args"][0] for line in (cli/"events.jsonl").read_text().splitlines()]==["run","resume"]
    latest=toml("latest.toml")
    assert latest["step"]==toml("status.toml")["step"]==3
    assert latest["sha256"]==file_digest(cli/"ck"/latest["file"])
    cfg=toml("config.toml")
    assert all(cfg["radiation"][k] for k in ("transient_ir","matched_ir","reconstruct_ir"))
    rows=list(records(cli/"solver.csv"))
    assert len(rows)==3
    for i in range(4):
        raw,t,state=read(cli/"ck"/f"ck_{i:09d}.h5",include_h2=False,precise=True)
        assert checkpoint_config(raw)==cfg and len(state["T"])==12
        if i:
            r=rows[i-1]
            assert int(r["step"])==i and t==stamp(r,"time")==clock_after(prev,float(r["dt_s"]))
        prev=t
    print("Managed run and resume",t)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    check(Path(sys.argv[1]))
