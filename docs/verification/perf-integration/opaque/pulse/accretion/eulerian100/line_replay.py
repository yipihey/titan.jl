"""Bind the two frozen-transfer ledgers and checks to their saved checkpoints."""
import csv
import math
from pathlib import Path
import re
import sys

from cloud_prefix import file_digest
from collapse import central
from compare import rows

CHECK = re.compile(r'\(step = (\d+), sha = "([a-f0-9]{64})", background = (true|false), '
                   r'extinction = (true|false), emission = (true|false), exact_frozen = (true|false)\)')


def paired(reference, compared, checks, steps):
    it = iter(compared)
    for i,ref,line in zip(steps,reference,checks,strict=True):
        match = CHECK.fullmatch(line)
        if not match or int(match[1])!=i:
            raise ValueError(f"missing transfer check at {i}")
        current,frozen = next(it,None),next(it,None)
        for item,mode in zip((ref,current,frozen),("original","current","original_continuum")):
            if item is None or item["mode"]!=mode or int(item["step"])!=i:
                raise ValueError(f"missing {mode} at {i}")
            if (not all(math.isfinite(float(x)) for k,x in item.items() if k!="mode")
                    or not 0<=int(item["different"])<=int(item["count"])
                    or int(item["count"])!=int(ref["count"])
                    or item["scale_erg_s"]!=ref["scale_erg_s"] or float(item["scale_erg_s"])<=0):
                raise ValueError(f"invalid transfer ledger at {i}")
        if match[6]=="true" and dict(frozen,mode="original")!=ref:
            raise ValueError("inconsistent frozen transfer")
        yield i,match[2],dict(zip(("inputs_equal","extinction_equal","emission_equal","frozen_equal"),
                                  match.groups()[2:],strict=True)),(ref,current,frozen)
    if next(it,None) is not None:
        raise ValueError("unexpected transfer rows")


def report(root,out,steps):
    checks = (s for s in (out/"compare.log").read_text().splitlines() if s.startswith("(step = "))
    for step,sha,equal,data in paired(rows(out/"reference.csv"),rows(out/"compare.csv"),checks,steps):
        if sha!=file_digest(root/"ck"/f"ck_{step:09d}.h5"):
            raise ValueError("checkpoint changed")
        rho,temp,x = central(root,step)
        for item in data:
            yield dict(**item,rho_c=rho,T_c=temp,xH2_c=x,**equal,sha256=sha)


if __name__=="__main__":
    root,out,*steps = sys.argv[1:]
    records = list(report(Path(root),Path(out),list(map(int,steps))))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
