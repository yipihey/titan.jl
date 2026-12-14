"""Check every published profile stream via loopback. Usage: ... URL > streams.csv"""
import csv
import gzip
import hashlib
import json
import sys
from urllib.parse import urljoin, urlsplit
from urllib.request import Request, urlopen


def measure(url):
    if urlsplit(url).hostname not in ("127.0.0.1","localhost","::1"):
        raise ValueError("Use the local viewer for the complete catalog")
    base = urljoin(url,"data/")
    with urlopen(base+"runs.json",timeout=30) as reply:
        runs = json.load(reply)["runs"]
    for run in runs:
        if not run["frames"]:
            continue
        path = base+run["name"]+"/frames.f32?v="+run["version"]
        with urlopen(Request(path,headers={"Accept-Encoding":"identity"}),timeout=60) as reply:
            raw = reply.read()
        headers = {"Accept-Encoding":"gzip","X-Titan-Layout":"byteplanes-v1"}
        with urlopen(Request(path,headers=headers),timeout=60) as reply:
            if (reply.getheader("Content-Encoding")!="gzip" or
                reply.getheader("X-Titan-Layout")!="byteplanes-v1" or
                reply.getheader("X-Titan-Offset")!="0"):
                raise ValueError("Unexpected profile response for "+run["name"])
            packed = reply.read()
        planes = gzip.decompress(packed)
        size,remainder = divmod(len(raw),4)
        if (remainder or len(planes)!=len(raw) or
            any(planes[i*size:(i+1)*size]!=raw[i::4] for i in range(4))):
            raise ValueError("Profile discrepancy for "+run["name"])
        stride = run.get("profile_stride",0)
        wire = packed
        if stride:
            headers["X-Titan-Layout"] = "frame-delta-v1"
            with urlopen(Request(path,headers=headers),timeout=60) as reply:
                if (reply.getheader("Content-Encoding")!="gzip" or
                    reply.getheader("X-Titan-Layout")!="frame-delta-v1" or
                    reply.getheader("X-Titan-Stride")!=str(stride) or
                    reply.getheader("X-Titan-Offset")!="0"):
                    raise ValueError("Unexpected delta response for "+run["name"])
                wire = reply.read()
            data = gzip.decompress(wire)
            delta = bytearray(len(raw))
            if len(data)!=len(raw):
                raise ValueError("Unexpected payload length")
            for i in range(4):
                delta[i::4] = data[i*size:(i+1)*size]
            for j in range(0,len(raw),stride):
                # Independent check against successive uncompressed frames.
                prior = int.from_bytes(raw[j-stride:j],"little") if j else 0
                frame = raw[j:j+stride]
                diff = int.from_bytes(delta[j:j+stride],"little")
                if (prior+diff)%(256**len(frame)) != int.from_bytes(frame,"little"):
                    raise ValueError("Delta mismatch for "+run["name"])
        yield (run["name"],run["frames"],stride,len(raw),len(packed),len(wire),hashlib.sha256(raw).hexdigest())


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("run","frames","stride","raw_bytes","plane_bytes","wire_bytes","raw_sha256"))
    writer.writerows(measure(sys.argv[1]))
