"""Prepare the pinned, disposable step-6400 experiments in a new directory."""

from pathlib import Path
import argparse
import re
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = "3ba00cf3a2670cb4dc76a54ce1b6ef10ab41754b"
FULL = "60c909bafa8d908ae48615ab5d5b5a3a4ed324a9"


def unpack(revision, folder, *paths):
    archive = subprocess.check_output(
        ["git", "archive", revision, "--", *paths], cwd=ROOT
    )
    subprocess.run(["tar", "-xf", "-", "-C", folder], input=archive, check=True)


def trace(folder):
    # Log maximum weighted residual, equation and block, plus stage exit.
    path = folder / "src/solver/NewtonKrylov.jl"
    text = path.read_text()
    text = text.replace("            trueres = 0.0", "            worst_idx = 1\n            trueres = 0.0")
    text = text.replace(
        "v > trueres && (trueres = v)\n            end",
        """v > trueres && (trueres = v; worst_idx = idx)
            end
            println("iter ",dt," ",θ," ",it," ",trueres," ",mod1(worst_idx,L.neqn)," ",cld(worst_idx,L.neqn)); flush(stdout)

""",
    )
    text = re.sub(
        r"return (\(converged = .*\))",
        r'local probe_result = \1; println("stage ",dt," ",θ," ",@__LINE__," ",probe_result); flush(stdout); return probe_result',
        text,
    )
    path.write_text(text)


def prepare(out):
    out.mkdir()
    shutil.copyfile(HERE / "probe.jl", out / "probe.jl")
    for variant in ("base", "simplex", "solver", "chemistry", "equilibrium", "limit", "rates", "full"):
        folder = out / variant
        folder.mkdir()
        unpack(FULL if variant == "full" else BASE, folder,
               "src", "Project.toml", "configs", "scripts", "data", "test/fixtures")
        shutil.copyfile(HERE.parent / "abn02-manifest.toml", folder / "Manifest.toml")
        if variant in ("simplex", "solver", "equilibrium", "limit", "rates"):
            unpack(FULL, folder, "src/hydro/Residuals.jl")
        if variant in ("solver", "equilibrium", "limit", "rates"):
            unpack(FULL, folder, "src/solver")
            # The new solver also accepts a tuple for this input.
            path = folder / "src/kinetics/PrimordialNet.jl"
            path.write_text(path.read_text().replace("δx::AbstractVector,", "δx,"))
        if variant in ("rates", "chemistry"):
            unpack(FULL, folder, "src/kinetics/PrimordialNet.jl")
        if variant in ("equilibrium", "limit"):
            # Separate the trace-ion equilibrium block from the molecular limit.
            base = path.read_text()
            revised = subprocess.check_output(
                ["git", "show", FULL + ":src/kinetics/PrimordialNet.jl"],
                cwd=ROOT, text=True,
            )
            marker = "    lnK_H2p       = lnK_H2p_noexp"
            first, last = (revised, base) if variant == "equilibrium" else (base, revised)
            path.write_text(first[:first.index(marker)] + last[last.index(marker):])
        trace(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    prepare(parser.parse_args().directory)
