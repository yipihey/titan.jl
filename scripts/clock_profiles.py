"""Lossless, fixed-stride numeric replay for the 100-shell moving cloud."""
from array import array
import hashlib
import json
import math
import os
from pathlib import Path
import struct
import sys
import tempfile

LAYOUT="cloud-f64-v1"
LEVELS=(0.2,0.1,0.05)
ZONES=100
CRITERIA=("steady","work","pressure","density","temperature")
HISTORY=("step","time","time_lo","dt","change","criterion","zone","attempt","work","passes",
         "energy","group","momentum","closure","L","mass_velocity","mass_radius")
SHELL=("mass","r","u","rho","T","pressure","h2","mp","stored","compression","viscosity",
       "line","group1","group2","group3","group4","group5","group6","forward","error")
STRIDE=8*(len(HISTORY)+ZONES*len(SHELL))
HEADER=struct.Struct("<8s32sdd")
MAGIC=b"TITANc01"


def signature(contract):
    return hashlib.sha256(json.dumps(contract,sort_keys=True).encode()).hexdigest()


def packed(steps,rows):
    if not steps or len(rows)!=len(steps)*ZONES:
        raise ValueError("Incomplete cloud history")
    numbers=array("d")
    previous=(0.,0.)
    for n,s in enumerate(steps,1):
        now=s["time"],s["time_lo"]
        if s["step"]!=n or not previous<now:
            raise ValueError("Invalid clock order")
        previous=now
        numbers.extend(CRITERIA.index(s[k]) if k=="criterion" else s[k] for k in HISTORY)
        for k,row in enumerate(rows[(n-1)*ZONES:n*ZONES],1):
            if row["step"]!=n or row["k"]!=k or row["time"]!=now[0]:
                raise ValueError("Invalid shell order")
            numbers.extend(row[key] for key in SHELL)
    if not all(map(math.isfinite,numbers)):
        raise ValueError("Nonfinite clock profile")
    if sys.byteorder!="little":
        numbers.byteswap()
    return numbers.tobytes()


def publish(path,contract,target,steps,rows):
    header=HEADER.pack(MAGIC,bytes.fromhex(signature(contract)),contract["limit"],target)
    data=packed(steps,rows)
    with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:
        try:
            f.write(header)
            f.write(data)
            f.close()
            os.replace(f.name,path)
        finally:
            Path(f.name).unlink(missing_ok=True)


class Bundle:
    """Expose only selected numeric records, never files from the model directory."""
    @classmethod
    def open(cls,root):
        meta=json.loads((Path(root)/"bundle.json").read_text())
        bundle=cls(root,meta["signatures"],meta["target"])
        for route in bundle.headers:
            bundle.read(route)
        return bundle

    def __init__(self,root,signatures,target):
        self.root=Path(root).resolve(strict=True)
        if not 0<target<math.inf or len(signatures)!=len(LEVELS):
            raise ValueError("Expected three levels and a common target")
        self.headers={}
        for i,(limit,sha) in enumerate(zip(LEVELS,signatures),1):
            if not isinstance(sha,str) or len(sha)!=64 or len(bytes.fromhex(sha))!=32:
                raise ValueError("Expected a SHA-256 contract")
            self.headers[f"/data/clock/{i}.bin"]=HEADER.pack(MAGIC,bytes.fromhex(sha),limit,target)
        self.meta=json.dumps(dict(layout=LAYOUT,limits=LEVELS,target=target,history=HISTORY,
                                  shell=SHELL,criteria=CRITERIA,zones=ZONES,contracts=signatures)).encode()

    def read(self,route):
        header=self.headers[route]
        path=self.root/Path(route).name
        if path.is_symlink() or not path.is_file():
            raise ValueError("Missing numeric profile")
        with path.open("rb") as f:
            if f.read(HEADER.size)!=header:
                raise ValueError("Changed clock experiment")
            data=f.read()
        if not data or len(data)%STRIDE:
            raise ValueError("Truncated numeric profile")
        return data
