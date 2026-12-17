"""Identify all solver and input differences in the fresh Run 96 trajectory."""
import json
from pathlib import Path
import subprocess
import sys

from cloud_prefix import pinned_provenance
from compare_cloud_states import compare
from compare_projection_window import save


def check(source):
    if not __debug__:
        raise ValueError("Assertions required")
    original,new = source/"original",source/"start"
    history = range(11)
    def inputs(root,revision):
        pinned_provenance(root,root/"pin/prefix.sha256",history)
        data = json.loads((root/"provenance.json").read_text())
        assert data.pop("git")==revision
        files = data.pop("files")
        args = data["args"]
        assert args.count("--out")==1
        args[args.index("--out")+1] = None
        return data,files
    a,left = inputs(original,"5cca66b4375fc5eb9ce5d0da346754240602c9fc")
    b,right = inputs(new,"6607545c565d626c57a2536a90d3b4e5048c1388")
    assert a==b and left.keys()==right.keys()
    assert {k for k in left if left[k]!=right[k]}=={
        "src/hydro/ResidualAssembly.jl","src/kinetics/PrimordialNet.jl",
        "src/solver/ThermalClosure.jl","src/solver/H2Coupling.jl"}
    for name in ("Manifest.toml","config.toml","boundary.toml"):
        assert (original/name).read_bytes()==(new/name).read_bytes()
    for n in history:
        paths = [d/"ck"/f"ck_{n:09d}.h5" for d in (original,new)]
        if n==0:
            subprocess.run(["h5diff","-q",*paths],check=True)
        rows = list(compare(*paths))
        yield dict(step=n,time_s=rows[0]["time_s"],**{
            r["field"]:r["max_abs"] for r in rows if r["field"] in
            ("T","rho","u","x_chem_2","x_chem_6","E_1","E_3")})


if __name__=="__main__":
    save(Path(sys.argv[2]),check(Path(sys.argv[1])))
