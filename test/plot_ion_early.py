"""Make a standalone, network-free replay of matched-mass samples."""
import csv
import json
from pathlib import Path
import sys


def build(root):
    with (root/"history.csv").open() as file:
        states=[r for r in csv.DictReader(file) if r["ref_u"] and int(r["step"])>=279]
    cases={}
    for r in states:
        label=f'{r["start"]} · {r["N"]}'
        cases.setdefault(label,[]).append(r)
    frames=list(cases.values())
    points=[]
    for group in zip(*frames,strict=True):
        r=group[0]
        assert all(b["step"]==r["step"] and b["ref_u"]==r["ref_u"] and
                   abs(float(b["elapsed"])-float(r["elapsed"]))<1e-8 for b in group)
        points.append([int(r["step"]),float(r["elapsed"]),float(r["ref_u"])/100,
                       *(float(b["u"])/100 for b in group)])
    assert len(points)==25 and len(cases)==5
    template=Path(__file__).with_name("ion_early.html").read_text()
    data=json.dumps(dict(labels=["Source",*cases.keys()],points=points),allow_nan=False)
    (root/"motion.html").write_text(template.replace("/*DATA*/",data))


if __name__=="__main__":
    build(Path(sys.argv[1]))
