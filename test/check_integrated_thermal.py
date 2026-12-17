"""Check the integrated thermal correction and restart against the independent replay."""
import argparse
from pathlib import Path
import subprocess

from check_native_cloud_lw import read, require
from compare_cloud_states import read as checkpoint, checkpoint_config, check_enabled


def verify(reference, result):
    rows = read(result/"checks.csv")
    expected = [(name,n) for name in ("capped","corrected","restart")
                for n in range(203 if name=="restart" else 202,205)]
    require([(r["name"],int(r["step"])) for r in rows]==expected,"Missing or reordered step")
    for row,(name,n) in zip(rows,expected,strict=True):
        enabled = name!="capped"
        base = reference/("corrected" if enabled else "capped")/"bins-1"
        original, actual = base/f"step-{n}.h5",result/f"{name}-{n}.h5"
        cost, = (r for r in read(base/"steps.csv") if int(r["step"])==n)
        energy, = (r for r in read(base/"conservation.csv") if int(r["step"])==n)
        require(float(row["escaped_erg"])==float(energy["h2_escaped_erg"]),"Changed escaped energy")
        for key in ("newton","gmres"):
            require(int(row[key])==int(cost[key]),"Changed "+key)
        require(int(row["trials"])==int(row["accepted"])==(3 if enabled else 0),
                "Unexpected correction count in this replay")
        if enabled:
            before,after = (checkpoint_config(checkpoint(p)[0]) for p in (original,actual))
            check_enabled(before,after,"solver","correct_thermal_groups")
            for group in ("/state","/controller","/meta"):
                subprocess.run(["h5diff","-q",original,actual,group,group],check=True)
        else:
            subprocess.run(["h5diff","-q",original,actual],check=True)
        if name=="restart":
            subprocess.run(["h5diff","-q",result/f"corrected-{n}.h5",actual],check=True)
    for name in ("capped","corrected","restart"):
        chosen = [r for r in rows if r["name"]==name]
        print(name,*(sum(int(r[key]) for r in chosen) for key in ("newton","gmres","accepted")))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference",type=Path)
    parser.add_argument("result",type=Path)
    verify(**vars(parser.parse_args()))
