"""Reconstruct the single-trial diagnostic in a fresh, disposable directory."""
from pathlib import Path
import argparse
import runpy
import shutil

here = Path(__file__).resolve().parent
late = here.parent / "late"
helpers = runpy.run_path(str(late / "prepare.py"))
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("directory", type=Path)
out = parser.parse_args().directory
out.mkdir()
helpers["unpack"]("f78495a91b7758c6cbd89313d0694a84297a9a31", out,
                  "src", "Project.toml", "configs", "data", "scripts", "test/fixtures")
shutil.copyfile(here.parent / "abn02-manifest.toml", out / "Manifest.toml")
helpers["trace"](out)
probe = (late / "probe.jl").read_text().replace("    L=EqLayout(cfg)", """    d = Titan.Config.config_to_dict(cfg)
    d["hydro"]["compatible_gravity_work"] = true
    d["solver"]["max_retries"] = 1
    cfg = Titan.Config.config_from_dict(d)
    L=EqLayout(cfg)""").replace("    for i in 1:m+3","    for i in 1:1")
(out / "probe.jl").write_text(probe)
