"""Lossless numeric histories with a fixed record size per moving grid."""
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
FRONT_HISTORY=HISTORY+("lw_largest","lw_alone","retry_above","retry_lw_alone")
SHELL=("mass","r","u","rho","T","pressure","h2","mp","stored","compression","viscosity",
       "line","group1","group2","group3","group4","group5","group6","forward","error")
STRIDE=8*(len(HISTORY)+ZONES*len(SHELL))
HEADER=struct.Struct("<8s32sdd")
MAGIC=b"TITANc01"
MESH_COUNTS=(100,115,115,145)


def signature(contract):
    return hashlib.sha256(json.dumps(contract,sort_keys=True).encode()).hexdigest()


def packed(steps,rows,zones=ZONES,history=HISTORY):
    if not steps or len(rows)!=len(steps)*zones:
        raise ValueError("Incomplete cloud history")
    numbers=array("d")
    previous=(0.,0.)
    for n,s in enumerate(steps,1):
        now=s["time"],s["time_lo"]
        if s["step"]!=n or not previous<now:
            raise ValueError("Invalid clock order")
        previous=now
        numbers.extend(CRITERIA.index(s[k]) if k=="criterion" else s[k] for k in history)
        for k,row in enumerate(rows[(n-1)*zones:n*zones],1):
            if row["step"]!=n or row["k"]!=k or row["time"]!=now[0]:
                raise ValueError("Invalid shell order")
            numbers.extend(row[key] for key in SHELL)
    if not all(map(math.isfinite,numbers)):
        raise ValueError("Nonfinite clock profile")
    if sys.byteorder!="little":
        numbers.byteswap()
    return numbers.tobytes()


def binary_header(sha,limit,target,zones,history=HISTORY):
    if history==FRONT_HISTORY:
        return HEADER.pack(b"TITANf01",bytes.fromhex(sha),limit,target)+struct.pack("<I",zones)
    if history!=HISTORY:
        raise ValueError("Unknown history schema")
    if zones==ZONES:
        return HEADER.pack(MAGIC,bytes.fromhex(sha),limit,target)
    return HEADER.pack(b"TITANm01",bytes.fromhex(sha),limit,target)+struct.pack("<I",zones)


def publish(path,contract,target,steps,rows,*,zones=ZONES,extend=False,history=HISTORY):
    header=binary_header(signature(contract),contract["limit"],target,zones,history)
    data=packed(steps,rows,zones,history)
    if extend and path.exists():
        # Previously displayed samples must still match a fresh audit.
        # Do not replace a longer history with a shorter restart.
        with path.open("rb") as f:
            if f.read(len(header))!=header:
                raise ValueError("Different profile contract")
            prior=f.read()
        stride=8*(len(history)+zones*len(SHELL))
        if not prior or len(prior)%stride or not data.startswith(prior):
            raise ValueError("Changed profile history")
        if len(data)==len(prior):
            return
    with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:
        try:
            f.write(header)
            f.write(data)
            f.close()
            os.replace(f.name,path)
        finally:
            Path(f.name).unlink(missing_ok=True)


class Bundle:
    history=HISTORY
    """Expose only selected numeric records, never files from the model directory."""
    name="clock"
    limits=LEVELS
    counts=(ZONES,)*len(LEVELS)

    @classmethod
    def open(cls,root):
        meta=json.loads((Path(root)/"bundle.json").read_text())
        bundle=cls(root,meta["signatures"],meta["target"])
        for route in bundle.headers:
            bundle.read(route)
        return bundle

    def __init__(self,root,signatures,target):
        self.root=Path(root).resolve(strict=True)
        if not 0<target<math.inf or len(signatures)!=len(self.limits):
            raise ValueError("Invalid level count or target")
        self.headers={}
        self.strides={}
        for i,(limit,sha,zones) in enumerate(zip(self.limits,signatures,self.counts,strict=True),1):
            if not isinstance(sha,str) or len(sha)!=64 or len(bytes.fromhex(sha))!=32:
                raise ValueError("Expected a SHA-256 contract")
            route=f"/data/{self.name}/{i}.bin"
            self.headers[route]=binary_header(sha,limit,target,zones,self.history)
            self.strides[route]=8*(len(self.history)+zones*len(SHELL))
        self.meta=json.dumps(dict(layout=LAYOUT,limits=self.limits,target=target,history=self.history,
                                  shell=SHELL,criteria=CRITERIA,zones=ZONES if self.name=="clock" else self.counts,
                                  contracts=signatures)).encode()

    def read(self,route):
        header=self.headers[route]
        path=self.root/Path(route).name
        if path.is_symlink() or not path.is_file():
            raise ValueError("Missing numeric profile")
        with path.open("rb") as f:
            if f.read(len(header))!=header:
                raise ValueError("Changed clock experiment")
            data=f.read()
        if not data or len(data)%self.strides[route]:
            raise ValueError("Truncated numeric profile")
        return data


class MeshBundle(Bundle):
    name="mesh"
    limits=(.1,)*len(MESH_COUNTS)
    counts=MESH_COUNTS


class FrontBundle(Bundle):
    """Native grids in fixed order, with the molecular reference last."""
    name="front"
    history=FRONT_HISTORY
    cases=("t8","g8","m4","m8")
    limits=(.1,)*len(cases)
    counts=(205,209,145,205)
