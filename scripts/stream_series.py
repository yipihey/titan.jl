"""Stage an accepted prefix of one continued streaming run for chronological verification.

Usage: stream_series.py FIRST LEG RESUMED_FROM LAST NEW_DIRECTORY
FIRST must end at the exact checkpoint supplied to the second Julia process.
Run 66 starts at step 1. Experimental mixed histories include work.csv
and may start at the step after a later reference checkpoint.
This only collects data. Verify the full history before using it.
"""
from hashlib import sha256
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory


def checksum(bundle):
    digest = sha256((bundle/"stream.h5").read_bytes()).hexdigest()
    if (bundle/"sha256").read_text().strip() != digest:
        raise ValueError(f"Changed checkpoint {bundle.name}")
    return digest


def restart_steps(folder, stop):
    path = folder/"resumed_at"
    if not path.exists():
        return []
    steps = [int(value) for value in path.read_text().split()]
    if not steps or steps != sorted(set(steps)) or steps[0] <= 0 or steps[-1] >= stop:
        raise ValueError("Invalid restart history")
    return steps


def collect(first, leg, parent, stop, dest):
    if dest.exists():
        raise FileExistsError(dest)
    k = int(parent.name.removeprefix("checkpoint-"))
    if not 0 < k < stop or checksum(first/f"checkpoint-{k}") != checksum(parent):
        raise ValueError("Wrong restart point")
    tables = ["steps.csv","restart.csv","cost.csv","writes.csv"]
    begin = 1
    if (first/"work.csv").is_file() or (leg/"work.csv").is_file():
        tables.append("work.csv")
        with (first/"steps.csv").open("rb") as source:
            source.readline()
            begin = int(source.readline().split(b",",1)[0])
        if not 1 <= begin <= k:
            raise ValueError("Bad mixed history start")
    with TemporaryDirectory(dir=dest.parent) as tmp:
        out = Path(tmp)/"series"
        out.mkdir()
        for name in tables:
            header, *start = (first/name).read_bytes().splitlines(keepends=True)
            with (leg/name).open("rb") as source:
                if header != source.readline() or len(start) != k-begin+1:
                    raise ValueError(f"Inconsistent {name}")
                records = start+[source.readline() for _ in range(k+1,stop+1)]
            with (out/name).open("xb") as f:
                f.write(header)
                for i,record in enumerate(records,begin):
                    if not record.endswith(b"\n") or int(record.split(b",",1)[0]) != i:
                        raise ValueError(f"Missing step {i} in {name}")
                    f.write(record)
        for i in range(begin,stop+1):
            folder = first if i <= k else leg
            bundle = folder/f"checkpoint-{i}"
            target = out/bundle.name
            target.mkdir()
            for name in ("stream.h5","sha256"):
                shutil.copyfile(bundle/name,target/name)
            checksum(target)
            shutil.copyfile(folder/f"step-{i}.h5",out/f"step-{i}.h5")
        history = restart_steps(first,k) + [k]
        if min(history)<begin:
            raise ValueError("Restart precedes the first retained step")
        (out/"resumed_at").write_text("".join(f"{step}\n" for step in history))
        out.rename(dest)


if __name__ == "__main__":
    first, leg, parent, last, target = sys.argv[1:]
    collect(Path(first),Path(leg),Path(parent),int(last),Path(target))
