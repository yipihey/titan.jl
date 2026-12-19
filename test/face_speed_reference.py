"""Acquire independent outer speeds in km/s for the explorer browser test."""
import json
from math import isfinite
from pathlib import Path
import sys

from cloud_prefix import pinned_provenance
from cloud_spectrum import check,checkpoint
from compare_cloud_states import read


def speeds(root,pin,start,stop):
    span = range(start,stop+1)
    pinned_provenance(root,pin,span)
    data = {}
    for step in span:
        _,_,state = read(checkpoint(root,step))
        check(state["r"][0]==0 and state["u"][0]==0 and all(map(isfinite,state["u"])),
              "Expected a stationary centre")
        data[step] = [v/1e5 for v in state["u"][1:]]
    return data


if __name__=="__main__":
    root,pin,out = map(Path,sys.argv[1:4])
    data = speeds(root,pin,*map(int,sys.argv[4:]))
    with out.open("x") as f:
        json.dump(data,f,allow_nan=False,separators=(",",":"))
    print(len(data),sum(map(len,data.values())))
