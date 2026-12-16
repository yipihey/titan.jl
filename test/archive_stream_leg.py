"""Build a new streaming archive from one finished Run 66 verification workspace.

The step argument selects legN, throughN and the accompanying checked exports.
Only publish after the copied archive passes the independent replay checks.
"""
import argparse
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

from check_stream_archive import ROOT, chemistry, closure, verify


def stage(source, stop, out):
    leg, series = source/f"leg{stop}", source/f"through{stop}"
    records = closure.rows(leg/"steps.csv")
    steps = [int(r["step"]) for r in records]
    if not steps or steps != list(range(stop-len(steps)+1, stop+1)):
        raise ValueError("Need the complete consecutive leg ending at the requested step")

    def copy(path, relative):
        target = out/relative
        target.parent.mkdir(parents=True, exist_ok=True)
        copyfile(path, target)

    for name in ("steps", "restart", "cost", "writes", "stages", "parent-stages"):
        copy(leg/f"{name}.csv", f"leg/{name}.csv")
    for name in ("restart.csv", "cost.csv"):
        copy(series/name, f"history/{name}")
    for name in ("frames.json", "snapshot.json", "frames.b4.gz", "perf.csv"):
        copy(source/f"view{stop}"/name, f"view/{name}")
    for step in steps:
        for name in ("sha256", "stream.h5"):
            path = Path(f"checkpoint-{step}")/name
            copy(leg/path, path)
        copy(leg/f"rows-{step}.h5", f"energy/rows-{step}.h5")
    for name in ("line_work.csv", "radiation_budget.csv"):
        copy(leg/name, f"energy/{name}")
    coverage = source/f"lw{stop}/coverage.csv"
    if coverage.is_file():
        copy(coverage, "lw/coverage.csv")
    if (source/f"coherence{stop}.csv").is_file():
        copy(source/f"coherence{stop}.csv", "coherence.csv")

    exports = {
        f"series{stop}.h5": "cloud.h5",
        f"frames{stop}/checked.csv": "checked.csv",
        f"bundles{stop}.csv": "bundles.csv",
        f"boundary{stop}.csv": "boundary.csv",
        f"cont{stop}/recovery.csv": "recovery.csv",
        f"cont{stop}/history.csv": "lw/history.csv",
        f"lw{stop}/index.csv": "lw/index.csv",
        f"faces{stop}.csv.gz": "lw/faces.csv.gz",
        f"summary{stop}.csv": "lw/summary.csv",
        f"closure{stop}.csv": "energy/closure.csv",
        f"verified{stop}.json": "energy/verified.json",
    }
    for name, dest in exports.items():
        copy(source/name, dest)
    chemistry.check(out, out, out/"chemistry", include_lw=True)
    (out/"chemistry/lw-step.csv").rename(out/"lw/lw-step.csv")


def archive(source, stop, dest, project):
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(dest)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        candidate = Path(tmp)/"candidate"
        stage(source, stop, candidate)
        with TemporaryDirectory() as audit:
            verify(candidate, Path(audit), project)
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        candidate.rename(dest)
    print("Verified and archived through step", stop, "in", dest)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workspace", type=Path)
    parser.add_argument("step", type=int)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--project", type=Path, default=ROOT)
    args = parser.parse_args()
    archive(args.workspace.resolve(strict=True), args.step, args.destination.absolute(),
            args.project.resolve(strict=True))
