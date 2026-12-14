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
        yield (run["name"],run["frames"],len(raw),len(packed),hashlib.sha256(raw).hexdigest())


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("run","frames","raw_bytes","wire_bytes","raw_sha256"))
    writer.writerows(measure(sys.argv[1]))
