"""Read-only explorer snapshot checks. Run with python3 -B test/test_explorer_server.py."""
from io import BytesIO
import gzip
import socket
import json
import hashlib
import math
import os
import runpy
import signal
import subprocess
import sys
import time
import struct
import tempfile
import threading
import unittest
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
viewer = runpy.run_path(str(ROOT / "scripts/explorer/serve.py"))
server = viewer["server"]
info = runpy.run_path(str(ROOT / "bin/titan"))["info"]


class Explorer(unittest.TestCase):
    def test_step_memory(self):
        read = viewer["step_memory"]
        with tempfile.TemporaryDirectory() as tmp:
            solver, history = Path(tmp)/"solver.csv", Path(tmp)/"samples.csv"
            header = "step,time_s,time_lo_s,dt_s,wall_s,newton,gmres"
            row = "3,7,0,4,1.23,5,9"
            solver.write_text(header+"\n"+row+"\n")
            self.assertEqual(read(solver,None,"abc"),{})
            header += ","+",".join(viewer["MEMORY"])
            row += ",12345,0.02,98765"
            history.write_text(header+",provenance\n"+row+",abc\n4,")
            measured = read(solver,history,"abc")
            self.assertEqual(measured[3]["step_gc_s"],.02)
            with self.assertRaises(ValueError):
                read(solver,history,"wrong")
            solver.write_text(header+"\n"+row+"\n")
            self.assertEqual(read(solver,None,"abc"),measured)
            solver.write_text(header+"\n"+row.replace("1.23","1.24")+"\n")
            with self.assertRaises(ValueError):
                read(solver,history,"abc")

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.run_dir = root = Path(temp.name)
        (root / "provenance.json").write_text(json.dumps(dict(
            git="a" * 40, args=["replay", "bounce"], files={"Project.toml": "abc"})))
        (root / "status.toml").write_text('state = "running"\nstep = 3\n')
        self.export = root / "export"
        self.export.mkdir()
        self.publish(2)
        (root / "conservation.csv").write_text(
            "step,dE_tot,flux_work,src_net,imbalance,rel_imbalance\n"
            "1,10,-5,4,1,0.1\n2,15,-6,10,-1,0.02\n3,17")
        http = server([root], 0, info)
        self.addCleanup(http.server_close)
        thread = threading.Thread(target=http.serve_forever, args=(0.01,))
        thread.start()
        self.addCleanup(thread.join)
        self.addCleanup(http.shutdown)
        self.url = f"http://127.0.0.1:{http.server_port}/"

    def publish(self, step):
        frames = [dict(n=1, off=8*i, s=[n, n/10]) for i,n in enumerate([0,step])]
        (self.export / "frames.json").write_text(json.dumps(dict(
            fields=[["logr","radius"],["logm","mass"]], scalars=["step","t_yr"], frames=frames)))
        (self.export / "frames.f32").write_bytes(struct.pack("<ffff",1,2,3,step))

    def get(self, url):
        with urlopen(self.url + url, timeout=3) as r:
            return r.read()

    def entry(self):
        return json.loads(self.get("data/runs.json"))["runs"][0]

    def test_curvature_checks_match_exact_step(self):
        from cloud_prefix import error_history
        estimates = self.run_dir/"step_errors.csv"
        # At fixed endpoints the two velocity slopes have opposite signs.
        g = 2-math.sqrt(2.)
        value = ((1-g)/3)*(1/g+1/(1-g))
        table = ("step,check,dt_s,rtol,limit,accepted,family,k,component,value,weight,scale,before,mid,after\n"
                 f"2,1,6,1,1.2,false,u,2,0,{4*value},1,1,0,4,0\n"
                 f"2,2,3,1,1.2,true,u,2,0,{value},1,1,0,1,0\n")
        names = ["step","dt_s","error_estimate","rejected_error"]
        values = [2,3,value,1]
        def parse(data):
            estimates.write_text(data)
            meta = {"scalars":names.copy(),"frames":[{"s":values.copy(),"n":3}]}
            viewer["join_estimates"](meta,estimates,{2:"trbdf2"})
            return meta.get("step_errors",{}).get(2)
        self.assertIsNone(parse(table[:-1]))
        extended = "".join(line+","+extra+"\n" for line,extra in zip(table.splitlines(),
            ("material_family,material_k,material_component,material_value",f"u,2,0,{4*value}",f"u,2,0,{value}")))
        self.assertEqual(parse(extended)[1]["material_value"],value)
        # With log(E+1) changing by one, the energy peak matches the velocity
        # example above. Its competing material peak is smaller.
        header,first,_ = extended.splitlines()
        radiation = f"2,2,3,1,1.2,true,E,3,2,{value},1,1,0,{math.expm1(1)},0,x,2,2,0.1"
        mixed = "\n".join((header,first,radiation,""))
        self.assertEqual(parse(mixed)[1]["material_family"],"x")
        for invalid in ("E,2,2,0.1","x,4,2,0.1","x,2,2,nan","x,2,2,2"):
            with self.assertRaises(ValueError):
                parse(mixed.replace("x,2,2,0.1",invalid))
        with self.assertRaises(ValueError):
            parse(extended.replace(",u,2,0,",",x,2,0,",1))
        with self.assertRaises(ValueError):
            parse(extended.rsplit(",",1)[0]+",100\n")
        rows = parse(table+"3,1,6")
        self.assertEqual([r["accepted"] for r in rows],[0,1])
        self.assertEqual([r["mid"] for r in rows],[4,1])
        solver = dict(zip(names,values),mode="trbdf2")
        self.assertEqual(error_history(estimates,{2:solver}),table.encode())
        for bad in (table.replace("u,2","u,4"),table.replace("0,4,0","0,5,0"),
                    table.replace("2,2,3","2,2,4"),table.replace("false","true")):
            with self.assertRaises(ValueError):
                parse(bad)

    def test_retry_breakdown_requires_all_attempts(self):
        history = self.run_dir / "radiation_midpoints.csv"
        table = ("step,check,dt_s,fraction,limit,retry\n"
                 "2,1,8,0.02,0.01,true\n2,2,4,0.01,0.01,false\n2,3,3,0,0.01,false\n")

        def parse(data, failures=0, mode="trbdf2"):
            history.write_text(data)
            frame = {"s": [2, 3, failures, 2]}
            meta = {"scalars": ["step", "dt_s", "rejected_newton", "rejected_error"],
                    "frames": [frame]}
            viewer["join_retries"](meta, history, {2: mode})
            return frame["s"][-2:]

        self.assertEqual(parse(table), [8, 1])
        # A partial last line can appear while the writer is appending.
        self.assertEqual(parse(table[:-1]), [None, None])
        self.assertEqual(parse(table, failures=1), [None, None])
        self.assertEqual(parse(table, mode="be_fallback"), [None, None])
        for bad in (table.replace("0.02", "0.0"), table.replace("2,2,4", "2,1,4"),
                    table.replace("2,3,3", "2,3,2"), table.replace("2,2,4", "2,2,8")):
            with self.assertRaises(ValueError):
                parse(bad)

    def test_moving_replay_is_explicit_and_immutable(self):
        page=ROOT/"docs/verification/primordial-cell/stages/transport/lines/moving/turn/results/replay.html"
        raw=page.read_bytes()
        paired=(page.parents[1]/"approach/paired/results/replay.html").read_bytes()
        with self.assertRaises(HTTPError) as err:
            self.get("paired.html")
        self.assertEqual(err.exception.code,404)
        self.assertNotIn("paired_replay",json.loads(self.get("data/runs.json")))
        with self.assertRaisesRegex(ValueError,"Changed paired"):
            server([self.run_dir],0,info,paired_sha256="0"*64)
        with self.assertRaises(HTTPError) as err:
            self.get("reversal.html")
        self.assertEqual(err.exception.code,404)
        self.assertNotIn("moving_replay",json.loads(self.get("data/runs.json")))
        with self.assertRaisesRegex(ValueError,"Changed reversal"):
            server([self.run_dir],0,info,reversal_sha256="0"*64)
        with server([self.run_dir],0,info,prefix="/view",reversal_sha256=hashlib.sha256(raw).hexdigest(),
                    paired_sha256=hashlib.sha256(paired).hexdigest()) as http:
            thread=threading.Thread(target=http.serve_forever,args=(0.01,))
            thread.start()
            try:
                url=f"http://127.0.0.1:{http.server_port}/view/"
                self.assertTrue(json.loads(urlopen(url+"data/runs.json").read())["moving_replay"])
                self.assertEqual(urlopen(url+"reversal.html").read(),raw)
                self.assertTrue(json.loads(urlopen(url+"data/runs.json").read())["paired_replay"])
                self.assertEqual(urlopen(url+"paired.html").read(),paired)
                with self.assertRaises(HTTPError) as err:
                    urlopen(url+"trials.tar.xz")
                self.assertEqual(err.exception.code,404)
            finally:
                http.shutdown()
                thread.join()

    def test_chemistry_replay_is_explicit_and_pinned(self):
        with self.assertRaises(HTTPError) as err:
            self.get("chemistry.html")
        self.assertEqual(err.exception.code,404)
        self.assertNotIn("chemistry_replay",json.loads(self.get("data/runs.json")))
        with self.assertRaises(HTTPError):
            self.get("cloud-100k.html")
        root=ROOT/"docs/verification/lw-predictor/origin/chemistry"
        page=viewer["chemistry_page"](root)
        extended=viewer["chemistry_page"](root/"span",extended=True)
        with patch.dict(server.__globals__,chemistry_page=lambda p,**kw: extended+b"x" if kw else page):
            with self.assertRaisesRegex(ValueError,"Changed chemistry extension"):
                server([],0,info,cloud_chemistry=True)
        with patch.dict(server.__globals__,chemistry_page=lambda p: page+b"changed"):
            with self.assertRaisesRegex(ValueError,"Changed chemistry"):
                server([],0,info,cloud_chemistry=True)
        with server([self.run_dir],0,info,prefix="/view",cloud_chemistry=True) as http:
            thread=threading.Thread(target=http.serve_forever,args=(0.01,))
            thread.start()
            try:
                url=f"http://127.0.0.1:{http.server_port}/view/"
                self.assertTrue(json.loads(urlopen(url+"data/runs.json").read())["chemistry_replay"])
                self.assertEqual(urlopen(url+"chemistry.html").read(),page)
                self.assertEqual(urlopen(url+"cloud-100k.html").read(),extended)
                with self.assertRaises(HTTPError) as missing:
                    urlopen(url+"results/sources.csv")
                self.assertEqual(missing.exception.code,404)
            finally:
                http.shutdown()
                thread.join()

    def test_verified_mesh_profiles(self):
        cp=viewer["clock_profiles"]
        for kind in (cp.MeshBundle,cp.FrontBundle):
            with self.subTest(view=kind.name):
                self.check_mesh_profiles(kind)

    def check_mesh_profiles(self,kind):
        cp=viewer["clock_profiles"]
        name=kind.name
        contracts=[dict(limit=.1,id=i) for i in range(4)]
        bundle=kind(self.run_dir,list(map(cp.signature,contracts)),5.)
        with server([],0,info,**{name+"_bundle":bundle}) as http:
            thread=threading.Thread(target=http.serve_forever)
            thread.start()
            try:
                url=f"http://127.0.0.1:{http.server_port}/"
                self.assertIn(f'data-study="{name}"'.encode(),urlopen(url).read())
                self.assertNotIn(b'?run=run69',urlopen(url+name+".html").read())
                self.assertTrue(json.loads(urlopen(url+"data/runs.json").read())[name+"_replay"])
                self.assertEqual(json.loads(urlopen(url+f"data/{name}/meta.json").read())["zones"],list(kind.counts))
                for i,n in enumerate(kind.counts,1):
                    path=self.run_dir/f"{i}.bin"
                    header=dict.fromkeys(kind.history,0.)
                    header.update(step=1,time=1.,criterion="work")
                    rows=[dict.fromkeys(cp.SHELL,0.)|dict(step=1,k=j+1,time=1.) for j in range(n)]
                    cp.publish(path,contracts[i-1],5.,[header],rows,zones=n,history=kind.history)
                    with urlopen(url+f"data/{name}/{i}.bin") as response:
                        expected=8*(len(kind.history)+n*len(cp.SHELL))
                        self.assertEqual(int(response.headers["X-Titan-Stride"]),expected)
                        self.assertEqual(len(response.read()),expected)
                for data in (path.read_bytes()[:-1],(self.run_dir/"3.bin").read_bytes()):
                    path.write_bytes(data)
                    with self.assertRaises(HTTPError):
                        urlopen(url+f"data/{name}/4.bin")
                with self.assertRaises(HTTPError):
                    urlopen(url+"data/clock/1.bin")
            finally:
                http.shutdown()
                thread.join()

    def test_extend_verified_profile(self):
        cp=viewer["clock_profiles"]
        path=self.run_dir/"front.bin"
        header=dict.fromkeys(cp.HISTORY,0.)|dict(criterion="pressure")
        row=dict.fromkeys(cp.SHELL,0.)
        def write(times,**extra):
            steps=[header|dict(step=i,time=t) for i,t in enumerate(times,1)]
            rows=[row|dict(step=i,time=t,k=k) for i,t in enumerate(times,1) for k in range(1,206)]
            cp.publish(path,dict(limit=.1,**extra),5.,steps,rows,zones=205,extend=True)
        write([1.])
        first=path.read_bytes()
        write([1.,2.])
        saved=path.read_bytes()
        self.assertTrue(saved.startswith(first))
        for times in ([1.],[1.,3.]):
            with self.assertRaisesRegex(ValueError,"history"):
                write(times)
        with self.assertRaisesRegex(ValueError,"contract"):
            write([1.,2.],driver="other")
        self.assertEqual(saved,path.read_bytes())

    def test_verified_physical_clock_updates(self):
        cp=viewer["clock_profiles"]
        contracts=[{"limit":v} for v in cp.LEVELS]
        bundle=cp.Bundle(self.run_dir,list(map(cp.signature,contracts)),5.)
        path=self.run_dir/"1.bin"
        def write(times,c=contracts[0]):
            history=[]
            rows=[]
            for i,t in enumerate(times,1):
                h=dict.fromkeys(cp.HISTORY,0.)
                h.update(step=i,time=t,criterion="pressure")
                history.append(h)
                for k in range(1,101):
                    a=dict.fromkeys(cp.SHELL,0.)
                    a.update(step=i,time=t,k=k,T=1.+i/k)
                    rows.append(a)
            cp.publish(path,c,5.,history,rows)
        write([1.])
        with self.assertRaises(HTTPError):
            self.get("clock.html")
        with server([self.run_dir],0,info,clock_bundle=bundle,prefix="/view") as http:
            thread=threading.Thread(target=http.serve_forever)
            thread.start()
            try:
                url=f"http://127.0.0.1:{http.server_port}/view/"
                self.assertTrue(json.loads(urlopen(url+"data/runs.json").read())["clock_replay"])
                self.assertIn(b"Compression and heating",urlopen(url+"clock.html").read())
                self.assertEqual(json.loads(urlopen(url+"data/clock/meta.json").read())["zones"],100)
                request=url+"data/clock/1.bin"
                first=urlopen(request).read()
                self.assertEqual(len(first),cp.STRIDE)
                self.assertEqual(struct.unpack_from("<d",first,8*(len(cp.HISTORY)+cp.SHELL.index("T")))[0],2.)
                prefix=f"{len(first)}:{hashlib.sha256(first).hexdigest()}"
                resume=Request(request,headers={"X-Titan-Prefix":prefix})
                self.assertEqual(urlopen(resume).read(),b"")
                write([1.,3.])
                with urlopen(resume) as response:
                    self.assertEqual(int(response.headers["X-Titan-Offset"]),len(first))
                    self.assertEqual(first+response.read(),urlopen(request).read())
                write([.5,3.])
                self.assertEqual(urlopen(resume).read(),urlopen(request).read())
                for bad in (b"bad",path.read_bytes()[:-1]):
                    path.write_bytes(bad)
                    with self.assertRaises(HTTPError) as err:
                        urlopen(request)
                    self.assertEqual(err.exception.code,409)
                write([1.],contracts[1])
                with self.assertRaises(HTTPError):
                    urlopen(request)
                with self.assertRaises(HTTPError) as err:
                    urlopen(url+"data/clock/1.bin/../state.toml")
                self.assertEqual(err.exception.code,404)
            finally:
                http.shutdown()
                thread.join()

    def test_pinned_run_numbers(self):
        paths = [self.run_dir,self.run_dir]
        prepare = viewer["prepare_runs"]
        runs = prepare(paths,info,run_numbers=[110,112])
        self.assertEqual([run.name for run in runs],["run110","run112"])
        for ids in ([110],[1,1],[1,0],[1,True]):
            with self.assertRaises(ValueError):
                prepare(paths,info,run_numbers=ids)
        with self.assertRaises(ValueError):
            prepare(paths,info,run_numbers=[110,112],first_run=110)

    def test_grid_labels(self):
        path = self.run_dir / "provenance.json"
        meta = json.loads(path.read_bytes())
        for args,key,value,label in [
            (["--grade-log=4"],"grade_log",4,"8 graded shells"),
            (["--grade-log","12"],"grade_log",12,"24 graded shells"),
            (["--refine-band","117","140","2"],"refine_band",[117,140,2],"shells 117–140 split ×2")]:
            meta["args"] = ["run","z19","--refine-log","35","4",*args]
            path.write_text(json.dumps(meta))
            entry = self.entry()
            self.assertEqual(entry["refine_log"],[35,4])
            self.assertEqual(entry[key],value)
            self.assertIn(label,entry["label"])

    def test_retire_catalog_prefix(self):
        with self.assertRaises(ValueError):
            server([self.run_dir], 0, info, first_run=0)
        with server([self.run_dir], 0, info, first_run=66) as http:
            thread = threading.Thread(target=http.serve_forever, args=(0.01,))
            thread.start()
            self.url = f"http://127.0.0.1:{http.server_port}/"
            try:
                runs = json.loads(self.get("data/runs.json"))["runs"]
                self.assertEqual([r["name"] for r in runs], ["run66"])
                for old in ("run1", "run65"):
                    with self.assertRaises(HTTPError) as err:
                        self.get(f"data/{old}/frames.json")
                    self.assertEqual(err.exception.code, 404)
                data = self.get("data/run66/frames.json?v=" + runs[0]["version"])
                self.assertEqual(len(json.loads(data)["frames"]), 2)
            finally:
                http.shutdown()
                thread.join()

    def test_lossless_planes_and_live_prefix(self):
        codec = viewer["profiles"]
        path = self.export/"frames.f32"
        old = path.read_bytes()
        # Signed zero, a noncanonical NaN, subnormal and infinity.
        tail = struct.pack("<4I",0x80000000,0x7fc00001,1,0x7f800000)*300
        path.write_bytes(old+tail)
        entry = self.entry()
        url = self.url+"data/run1/frames.f32?v="+entry["version"]
        headers = {"X-Titan-Layout":codec.LAYOUT,"Accept-Encoding":"gzip"}
        def fetch(prefix, expected, start, compressed=True):
            headers["X-Titan-Prefix"] = prefix
            with urlopen(Request(url,headers=headers),timeout=3) as r:
                self.assertEqual(r.headers["X-Titan-Offset"],str(start))
                self.assertEqual(r.headers["X-Titan-Layout"],codec.LAYOUT)
                self.assertEqual(r.headers["Content-Encoding"],"gzip" if compressed else None)
                data = gzip.decompress(r.read()) if compressed else r.read()
                self.assertEqual(codec.interleave(data),expected)
        prefix = f"{len(old)}:{hashlib.sha256(old).hexdigest()}"
        fetch(prefix,tail,len(old))
        for bad in ("", "1:0", prefix+"f", "0"*100+prefix, "16:"+"0"*64):
            fetch(bad,old+tail,0)
        headers["Accept-Encoding"] = "*;q=1, gzip;q=0"
        fetch(prefix,tail,len(old),False)
        self.assertEqual(self.get(url[len(self.url):]),old+tail)
        path.write_bytes(tail+old)
        with self.assertRaises(HTTPError) as stale:
            fetch(prefix,tail,len(old))
        self.assertEqual(stale.exception.code,409)
        url = self.url+"data/run1/frames.f32?v="+self.entry()["version"]
        fetch(prefix,tail+old,0,False)

    def test_frame_delta_borrow_partial_append_and_restart(self):
        codec = viewer["profiles"]
        path = self.export/"frames.f32"
        old = path.read_bytes()
        # Carry across a sample, wrap across the frame boundary, NaN,
        # signed zero and a partially published last frame.
        tail = struct.pack("<9I",0xffffffff,0xffffffff,0,0,1,0,0x7fc00001,0x80000000,0)
        path.write_bytes(old+tail)
        entry = self.entry()
        self.assertEqual(entry["profile_layout"],codec.DELTA)
        self.assertEqual(entry["profile_stride"],8)
        url = self.url+"data/run1/frames.f32?v="+entry["version"]
        for prior,offset in [(b"",0),(old,len(old)),(old[:4],4),(old[::-1],0)]:
            headers = {"X-Titan-Layout":codec.DELTA}
            if prior:
                headers["X-Titan-Prefix"] = f"{len(prior)}:{hashlib.sha256(prior).hexdigest()}"
            with urlopen(Request(url,headers=headers),timeout=3) as r:
                self.assertEqual(int(r.headers["X-Titan-Offset"]),offset)
                stride = int(r.headers["X-Titan-Stride"])
                delta = codec.interleave(r.read())
            self.assertEqual(stride,8)
            self.assertEqual(delta[:8],(old+tail)[offset:offset+8])
            self.assertEqual(prior[:offset]+codec.frame_delta(delta,stride,decode=True),old+tail)
        self.assertEqual(codec.fixed_stride({"frames":[{"n":1},{"n":2}]}),0)

    def test_compact_series_replay(self):
        codec = viewer["profiles"]
        raw = struct.pack("<4I",0x80000000,0xffffffff,0x7fc00001,1)
        (self.export/"frames.f32").write_bytes(raw+b"next")
        source = viewer["Run"](self.run_dir,1,info)
        with tempfile.TemporaryDirectory() as folder:
            dest = Path(folder)/"saved"
            codec.pack(source,dest,compact=True)
            saved = viewer["Run"](dest,1,info)
            self.assertEqual(saved.read("frames.f32",saved.version()),raw)
            self.assertEqual(saved.read("frames.json",saved.version()),
                             source.read("frames.json",source.version()))
            http = server([dest],0,info)
            self.addCleanup(http.server_close)
            thread = threading.Thread(target=http.serve_forever,args=(0.01,))
            thread.start()
            self.addCleanup(thread.join)
            self.addCleanup(http.shutdown)
            url = f"http://127.0.0.1:{http.server_port}/data/run1/frames.f32?v={saved.version()}"
            headers = {"X-Titan-Layout":codec.DELTA,"Accept-Encoding":"gzip"}
            with urlopen(Request(url,headers=headers),timeout=3) as response:
                data = response.read()
                if response.headers.get("Content-Encoding")=="gzip":
                    data = gzip.decompress(data)
                self.assertEqual(codec.frame_delta(codec.interleave(data),8,decode=True),raw)
            (dest/codec.BINARY).write_bytes(b"ambiguous")
            with self.assertRaisesRegex(ValueError,"layout"):
                viewer["Run"](dest,1,info)
            (dest/codec.BINARY).unlink()
            (dest/codec.ARCHIVE).write_bytes(b"bad")
            with self.assertRaisesRegex(ValueError,"Changed packed"):
                viewer["Run"](dest,1,info)

    def test_compact_requires_a_fixed_frame_size(self):
        meta = self.export/"frames.json"
        doc = json.loads(meta.read_bytes())
        doc["frames"][-1]["n"] = 2
        meta.write_text(json.dumps(doc))
        (self.export/"frames.f32").write_bytes(bytes(24))
        with tempfile.TemporaryDirectory() as folder:
            dest = Path(folder)/"saved"
            with self.assertRaisesRegex(ValueError,"equal-sized"):
                viewer["profiles"].pack(viewer["Run"](self.export,1,info),dest,compact=True)
            self.assertFalse(dest.exists())

    def test_packed_delta_and_legacy_copy(self):
        codec = viewer["profiles"]
        raw = (self.export/"frames.f32").read_bytes()
        with tempfile.TemporaryDirectory() as folder:
            dest = Path(folder)/"saved"
            codec.pack(viewer["Run"](self.run_dir,1,info),dest)
            manifest = dest/codec.INDEX
            doc = json.loads(manifest.read_text())
            self.assertEqual(doc["layout"],codec.DELTA)
            # Reproduce a legacy byte-plane archive and validate its digest.
            packed = gzip.compress(codec.planes(raw),mtime=0)
            (dest/codec.BINARY).write_bytes(packed)
            doc["files"][codec.BINARY] = hashlib.sha256(packed).hexdigest()
            manifest.write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError,"profile digest"):
                viewer["Run"](dest,2,info)
            doc["layout"] = codec.LAYOUT
            manifest.write_text(json.dumps(doc))
            run = viewer["Run"](dest,2,info)
            self.assertEqual(run.describe()["profile_layout"],codec.LAYOUT)
            self.assertEqual(run.read("frames.f32",run.version()),raw)

    def test_live_text_prefix_after_ledger_join(self):
        def read(key, prefix=b""):
            entry = self.entry()
            url = self.url+"data/run1/"+key+"?v="+entry["version"]
            headers = {"X-Titan-Layout":entry["text_layout"],
                       "X-Titan-Prefix":f"{len(prefix)}:{hashlib.sha256(prefix).hexdigest()}"}
            with urlopen(Request(url,headers=headers),timeout=3) as r:
                self.assertEqual(r.headers["Cache-Control"], "no-store")
                self.assertEqual(r.headers["X-Titan-Layout"], "text-v1")
                start = int(r.headers["X-Titan-Offset"])
                combined = prefix[:start] + r.read()
            self.assertEqual(combined,self.get(url[len(self.url):]))
            return start,combined

        key = "frames.json"
        _,old = read(key)
        meta = json.loads((self.export/key).read_bytes())
        meta["frames"].append(dict(n=1,off=16,s=[3,0.3]))
        (self.export/key).write_text(json.dumps(meta))
        offset,new = read(key,old[:-2])
        self.assertEqual(offset,len(old)-2)
        ledger = self.run_dir/"conservation.csv"
        ledger.write_text(ledger.read_text().replace("0.02","0.03"))
        self.assertEqual(read(key,new[:-2])[0],0)

    def test_live_csv_prefix_with_partial_line(self):
        path = self.export/"perf.csv"
        old = b"step,t_s\n1,"
        path.write_bytes(old+b"2\n")
        headers = {"X-Titan-Layout":"text-v1",
                   "X-Titan-Prefix":f"{len(old)}:{hashlib.sha256(old).hexdigest()}"}
        def read():
            url = self.url+"data/run1/perf.csv?v="+self.entry()["version"]
            with urlopen(Request(url,headers=headers),timeout=3) as r:
                return int(r.headers["X-Titan-Offset"]),r.read()
        self.assertEqual(read(),(len(old),b"2\n"))
        path.write_bytes(old)
        self.assertEqual(read(),(len(old),b""))
        path.write_bytes(old[:-1])
        self.assertEqual(read(),(0,old[:-1]))

    def test_revalidate_only_complete_current_profiles(self):
        path = self.export/"frames.f32"
        raw = path.read_bytes()
        stamp = path.stat()
        entry = self.entry()
        url = self.url+"data/run1/frames.f32?v="+entry["version"]
        headers = {"X-Titan-Layout":viewer["profiles"].LAYOUT}
        def fetch():
            return urlopen(Request(url,headers=headers),timeout=3)
        with fetch() as r:
            tag = r.headers["ETag"]
            self.assertTrue(tag)
            self.assertEqual(r.headers["Cache-Control"],"private, no-cache, must-revalidate")
        headers["If-None-Match"] = tag
        with self.assertRaises(HTTPError) as cached:
            fetch()
        self.assertEqual(cached.exception.code,304)
        self.assertEqual(cached.exception.headers["ETag"],tag)
        self.assertEqual(cached.exception.read(),b"")
        headers["X-Titan-Prefix"] = f"4:{hashlib.sha256(raw[:4]).hexdigest()}"
        with fetch() as r:
            self.assertEqual(r.headers["Cache-Control"],"no-store")
            self.assertIsNone(r.headers["ETag"])
            self.assertEqual(viewer["profiles"].interleave(r.read()),raw[4:])
        del headers["X-Titan-Prefix"]
        path.write_bytes(raw[::-1])
        os.utime(path,ns=(stamp.st_atime_ns,stamp.st_mtime_ns))
        self.assertEqual(self.entry()["version"],entry["version"])
        with fetch() as r:
            self.assertNotEqual(r.headers["ETag"],tag)
            self.assertEqual(viewer["profiles"].interleave(r.read()),raw[::-1])
        path.write_bytes(raw+raw)
        with self.assertRaises(HTTPError) as stale:
            fetch()
        self.assertEqual(stale.exception.code,409)

    def test_snapshot_preserves_joined_metadata_and_rejects_changes(self):
        codec = viewer["profiles"]
        run = viewer["Run"](self.run_dir,1,info)
        original = run.describe()
        meta = run.read("frames.json",original["version"])
        raw = run.read("frames.f32",original["version"])
        with self.assertRaises(ValueError):
            codec.pack(run,self.export/"frozen")
        with tempfile.TemporaryDirectory() as d:
            dest = Path(d)/"saved"
            codec.pack(run,dest)
            with self.assertRaises(FileExistsError):
                codec.pack(run,dest)
            self.assertFalse((dest/"frames.f32").exists())
            saved = viewer["Run"](dest,2,info)
            e = saved.describe()
            self.assertEqual(e["status"],"saved")
            self.assertEqual(e["provenance_id"],original["provenance_id"])
            self.assertEqual(saved.read("frames.json",e["version"]),meta)
            self.assertEqual(saved.read("frames.f32",e["version"]),raw)
            self.publish(3)
            self.assertEqual(saved.read("frames.f32",e["version"]),raw)
            (dest/codec.BINARY).write_bytes(b"bad")
            with self.assertRaises(ValueError):
                saved.read("frames.f32",e["version"])
            with self.assertRaises(ValueError):
                viewer["Run"](dest,2,info)

    def test_identical_replacement_in_mixed_catalog(self):
        codec = viewer["profiles"]
        live = viewer["Run"](self.run_dir,1,info)
        with tempfile.TemporaryDirectory() as folder:
            dest = Path(folder)/"saved"
            codec.pack(live,dest)
            saved = viewer["Run"](dest,2,info)
            def replace(name,content):
                temp = dest/"replacement"
                temp.write_bytes(content)
                temp.replace(dest/name)
            def catalog():
                return viewer["run_catalog"]([live,saved])
            first = catalog()[1]
            raw = saved.read("frames.f32",first["version"])
            binary = (dest/codec.BINARY).read_bytes()
            replace(codec.BINARY,binary)
            self.publish(3)
            with self.assertRaisesRegex(ValueError,"changed before read"):
                saved.read("frames.f32",first["version"])
            current,replay = catalog()
            self.assertEqual(current["step"],3)
            self.assertEqual(replay["step"],2)
            self.assertNotEqual(first["version"],replay["version"])
            self.assertEqual(raw,saved.read("frames.f32",replay["version"]))
            with self.assertRaisesRegex(ValueError,"changed before read"):
                saved.read("frames.f32",first["version"])
            changed = bytes([binary[0]^1])+binary[1:]
            replace(codec.BINARY,changed)
            with self.assertRaisesRegex(ValueError,"Changed packed explorer file"):
                catalog()
            doc = json.loads((dest/codec.INDEX).read_bytes())
            doc["files"][codec.BINARY] = hashlib.sha256(changed).hexdigest()
            replace(codec.INDEX,json.dumps(doc).encode())
            with self.assertRaisesRegex(ValueError,"Changed packed snapshot index"):
                catalog()

    def test_stream_progress_is_provisional(self):
        latest = viewer["stream_progress"].latest
        root = self.run_dir.resolve()
        # A short advance can change only the low part of the clock.
        base = dict(step=9,time_s=2.0**55,time_lo_s=0.0)
        future = root/"next-leg"
        self.assertIsNone(latest(future,base))
        future.symlink_to(root,target_is_directory=True)
        with self.assertRaises(ValueError):
            latest(future,base)
        future.unlink()
        future.mkdir()
        self.assertIsNone(latest(future,base))
        (root/"steps.csv").write_text(
            "step,time,time_lo,dt,niters,gmres\n10,36028797018963968,1,1,13,122\n11,")
        (root/"restart.csv").write_text(
            "step,newton_rejections,error_rejections,bytes\n10,1,0,3\n")
        commits = root/"writes.csv"
        commits.write_text("step,time,bytes\n10,0.1,123")
        self.assertIsNone(latest(root,base))
        bundle = root/"checkpoint-10"
        bundle.mkdir()
        (bundle/"stream.h5").write_bytes(b"abc")
        (bundle/"sha256").write_text(hashlib.sha256(b"abc").hexdigest())
        commits.write_text("step,time,bytes\n10,0.1,123\n11,")
        report = latest(root,base)
        self.assertEqual((report["step"],report["gmres"],report["newton_retries"]),(10,122,1))
        for changed in ({"step":8},{"time_lo_s":0.125}):
            with self.assertRaises(ValueError):
                latest(root,base | changed)
        (bundle/"stream.h5").write_bytes(b"bad")
        with self.assertRaises(ValueError):
            latest(root,base)
        (bundle/"stream.h5").unlink()
        (bundle/"stream.h5").symlink_to(commits)
        with self.assertRaises(ValueError):
            latest(root,base)
        with self.assertRaises(ValueError):
            server([root],0,info,stream_progress=[(root,root)])

    def test_idle_connection_does_not_block_catalog(self):
        port = int(self.url.split(":")[-1].rstrip("/"))
        with socket.create_connection(("127.0.0.1",port),timeout=3) as client:
            client.sendall(b"GET / HTTP/1.0\r\n")
            self.assertEqual(self.entry()["frames"],2)

    def test_progress_retained_stage_counts(self):
        root = self.run_dir.resolve()
        base = dict(step=9,time_s=10.,time_lo_s=0.)
        latest = viewer["stream_progress"].latest
        digest = '0d024e6a6cd2c97c522b3c4c38beb711c429c11b4c0014d9f17aeb5e67bfdab6'
        (root/"steps.csv").write_text(
            "step,time,time_lo,dt,niters,gmres,balance,err_est\n10,11,0,1,13,122,2e-8,0.01\n")
        (root/"restart.csv").write_text(
            "step,newton_rejections,error_rejections,bytes,angular\n10,1,0,3,source\n")
        (root/"writes.csv").write_text("step,time,bytes\n10,0.1,123\n")
        bundle = root/"checkpoint-10"
        bundle.mkdir()
        (bundle/"stream.h5").write_bytes(b"abc")
        (bundle/"sha256").write_text(hashlib.sha256(b"abc").hexdigest())
        self.assertNotIn("stages",latest(root,base))
        header = ("step,time,time_lo,dt,stage,solves,newton,gmres,relative,thermal,angular,"
                  "recorder,other_newton,other_gmres\n")
        tr = f"10,11,0,1,midpoint,2,6,48,1e-9,2e-8,source,{digest},1,30\n"
        bdf = f"10,11,0,1,endpoint,2,6,44,1e-9,1e-8,source,{digest},1,30\n"
        stages = root/"stages.csv"
        stages.write_text(header+tr+bdf+tr.replace("10,11","11,12")+"11,")
        report = latest(root,base)
        self.assertEqual(report["stages"],dict(midpoint=dict(newton=6,gmres=48),
                                               endpoint=dict(newton=6,gmres=44)))
        self.assertEqual((report["outside_gmres"],report["error_estimate"]),(30,.01))
        for bad in (bdf.rstrip(),tr,bdf.replace("source","changed"),bdf.replace("44","45"),
                    bdf.replace("1e-8","nan"),bdf.replace("10,11","10,12")):
            stages.write_text(header+tr+bad)
            with self.assertRaises(ValueError):
                latest(root,base)

    def test_shell_geometry_requires_checkpoint_input(self):
        config,latest = self.run_dir/"config.toml",self.run_dir/"latest.toml"
        self.assertFalse(self.entry()["regular_sphere"])
        for geometry,centre in [("plane","true"),("spherical","false"),("spherical","true")]:
            config.write_text(f'[mesh]\ngeometry="{geometry}"\nregular_centre={centre}\n')
            latest.write_text(f'config="{hashlib.sha256(config.read_bytes()).hexdigest()}"\n')
            entry = self.entry()
            self.assertEqual(entry["regular_sphere"], geometry=="spherical" and centre=="true")
        config.write_text(config.read_text()+"\n")
        changed = self.entry()
        self.assertFalse(changed["regular_sphere"])
        self.assertNotEqual(changed["version"],entry["version"])
        self.assertEqual(changed["binary_version"],entry["binary_version"])
        with self.assertRaises(HTTPError):
            self.get("data/run1/frames.json?v="+entry["version"])
        latest.write_text("invalid")
        self.assertFalse(self.entry()["regular_sphere"])

    def test_photon_bands_require_pinned_config_and_matching_fields(self):
        config = self.run_dir/"config.toml"
        index = self.export/"frames.json"
        meta = json.loads(index.read_bytes())
        def pin(edges,ng=2,enabled="true"):
            config.write_text(f"[radiation]\nenabled={enabled}\nngroups={ng}\nedges_ev={edges}\n")
            digest = hashlib.sha256(config.read_bytes()).hexdigest()
            (self.run_dir/"latest.toml").write_text(f'config="{digest}"\n')
            return self.entry()
        key = "radiation_edges_ev"
        self.assertNotIn(key,pin("[11.2]"))
        meta["fields"] = [["logE_1","IR"],["logE_3","opt"]]
        index.write_text(json.dumps(meta))
        self.assertNotIn(key,self.entry())
        meta["fields"][1][0] = "logE_2"
        index.write_text(json.dumps(meta))
        entry = self.entry()
        self.assertEqual(entry[key],[11.2])
        with tempfile.TemporaryDirectory() as tmp:
            frozen = Path(tmp)/"saved"
            viewer["profiles"].pack(viewer["Run"](self.run_dir,1,info),frozen)
            self.assertEqual(viewer["Run"](frozen,1,info).describe()[key],entry[key])
        changed = pin("[11.20000001]")
        self.assertNotEqual(changed["version"],entry["version"])
        self.assertEqual(changed["binary_version"],entry["binary_version"])
        config.write_text(config.read_text()+"\n")
        self.assertNotIn(key,self.entry())
        for invalid in ("[true]","[nan]","[inf]","[-1]","[0]","[1,2]","[]"):
            self.assertNotIn(key,pin(invalid))
        self.assertNotIn(key,pin("[11.2]",3))
        self.assertNotIn(key,pin("[11.2]",enabled="false"))
        self.assertIsNone(viewer["radiation_edges"]([2,1],3))
        self.assertIsNone(viewer["radiation_edges"]([1,1],3))

    def test_central_work_requires_pinned_fixed_sphere_and_halo(self):
        config = self.run_dir/"config.toml"
        boundary = self.run_dir/"boundary.toml"
        config.write_text("""[mesh]
geometry="spherical"
regular_centre=true
mode="eulerian"
inner_mass=0.0
[hydro]
compatible_gravity_work=true
hydrostatic=false
gravity="newtonian"
[microphysics]
eos="free_energy"
kinetics="primordial_coupled"
""")
        boundary.write_text('inner_kind="wall"\n[ext_halo]\nr_tab=[2e17]\nrho_tab=[3e-20]\n')
        def pin():
            (self.run_dir/"latest.toml").write_text(
                f'config="{hashlib.sha256(config.read_bytes()).hexdigest()}"\n'
                f'boundary="{hashlib.sha256(boundary.read_bytes()).hexdigest()}"\n')
        pin()
        entry = self.entry()
        self.assertEqual(entry["central_work"],{"r":2e17,"rho":3e-20})
        with tempfile.TemporaryDirectory() as tmp:
            frozen = Path(tmp)/"saved"
            viewer["profiles"].pack(viewer["Run"](self.run_dir,1,info),frozen)
            saved = viewer["Run"](frozen,1,info).describe()
            self.assertEqual(saved["central_work"],entry["central_work"])
        boundary.write_text('inner_kind="wall"\n')
        changed = self.entry()
        self.assertNotIn("central_work",changed)
        self.assertNotEqual(changed["version"],entry["version"])
        self.assertEqual(changed["binary_version"],entry["binary_version"])
        pin()
        self.assertEqual(self.entry()["central_work"],{"rho":0})
        config.write_text(config.read_text().replace("eulerian","adaptive"))
        pin()
        self.assertNotIn("central_work",self.entry())

    def test_review_follows_provenance_independently_of_status(self):
        original = self.entry()
        with patch.dict(viewer["REVIEWS"], {original["provenance_id"]: "Review text"}):
            reviewed = self.entry()
            self.assertEqual(reviewed["review"], "Review text")
            self.assertIn("Review text", reviewed["label"])
            self.assertEqual(reviewed["status"], original["status"])
            with (self.run_dir / "provenance.json").open("a") as stream:
                stream.write(" ")
            self.assertNotIn("review", self.entry())

    def test_retry_below_minimum_is_a_proposal(self):
        config = self.run_dir/"config.toml"
        config.write_text("[solver]\ndt_min=0.0001\n")
        sha = hashlib.sha256(config.read_bytes()).hexdigest()
        checkpoint = self.run_dir/"latest.toml"
        checkpoint.write_text(f'step=2\nfile="ck_000000002.h5"\nconfig="{sha}"\n')
        record = self.run_dir/"status.toml"
        failure = ('state="failed"\nfailure_mode="failed"\nstep=2\n'
                   'checkpoint="ck_000000002.h5"\nattempt_dt_s=0.00009\n')
        record.write_text(failure)
        self.assertEqual(self.entry()["retry_stop"],dict(proposed_s=.00009,minimum_s=.0001))
        self.assertNotIn("clock_stop",self.entry())
        for a,b in (("step=2","step=3"),("0.00009","0.0001"),("0.00009","+inf"),
                    ("0.00009","0"),("failed","running"),("000002","000003")):
            record.write_text(failure.replace(a,b))
            self.assertNotIn("retry_stop",self.entry())
        record.write_text(failure)
        config.write_text("[solver]\ndt_min=0.001\n")
        self.assertNotIn("retry_stop",self.entry())

    def test_clock_stop(self):
        record = self.run_dir/"status.toml"
        failure = ('state = "failed"\nstep = 2\nfailure_mode = "time_resolution"\n'
                   'time_s = 1.3691189485241373e14\nattempt_dt_s = 0.007\nattempt_error = +inf\n')
        record.write_text(failure)
        self.assertEqual(self.entry()["clock_stop"],dict(time_s=1.3691189485241373e14,
                         attempt_dt_s=.007,spacing_s=.015625))
        for prior,new in (("0.007","0.008"),("0.007","+inf"),("0.007","-1"),
                          ("failed","running"),("time_resolution","newton")):
            record.write_text(failure.replace(prior,new))
            self.assertNotIn("clock_stop",self.entry())

    def test_line_depth_replay(self):
        from cloud_prefix import INPUTS
        root = self.run_dir
        pin, audit = root/"prefix.sha256",root/"depth.csv"
        (root/"ck").mkdir()
        names = [*INPUTS,"ck/ck_000000000.h5"]
        for name in names:
            (root/name).touch()
        pin.write_text("".join(hashlib.sha256((root/name).read_bytes()).hexdigest()+
                               "  "+name+"\n" for name in names))
        fields = viewer["DEPTH_FIELDS"]
        record = dict(prefix_sha256=hashlib.sha256(pin.read_bytes()).hexdigest(),
                      step=0,time_s=0,time_lo_s=0,dt_s=2,line=23,tau=.99,wavelength_um=9.665,
                      vu=0,Ju=5,vl=0,Jl=3,above_one=0,bound_line=23,abs_bound=1.02,
                      possible_thick=1,transitions=231,spontaneous_erg_s=3,escape_erg_s=2)
        def check(**changes):
            data = record | changes
            audit.write_text(",".join(data)+"\n"+",".join(map(str,data.values()))+"\n")
            replay = viewer["scalar_history"](root,pin,audit,depth=True)
            meta = dict(scalars=["step","time_s","time_lo_s","dt_s","h2_escape"],
                        frames=[dict(n=1,s=[i,i,0,2,2]) for i in range(2)])
            viewer["join_scalar_history"](meta,replay,"depth")
            return meta
        meta = check()
        self.assertEqual(meta["frames"][0]["s"][5:],[record[k] for k in fields])
        self.assertEqual(meta["frames"][1]["s"][5:],[None]*len(fields))
        self.assertEqual(meta["depth_replay_id"],hashlib.sha256(audit.read_bytes()).hexdigest())
        for k,v in [("tau",1.1),("abs_bound",.98),("above_one",1),("step",1),
                    ("possible_thick",0),("transitions",22),("wavelength_um","nan"),
                    ("Ju",3.5),("time_lo_s",1e-19),("prefix_sha256","a"*64),("escape_erg_s",1)]:
            with self.subTest(field=k),self.assertRaises(ValueError):
                check(**{k:v})

    def test_ir_prefix_and_exact_clocks(self):
        from cloud_prefix import INPUTS
        root = self.run_dir
        pin, audit = root/"prefix.sha256", root/"audit.csv"
        names = [*INPUTS, "ck/ck_000000000.h5", "ck/ck_000000001.h5"]
        (root/"ck").mkdir()
        for name in names:
            (root/name).touch()
        pin.write_text("".join(hashlib.sha256((root/name).read_bytes()).hexdigest()+
                               "  "+name+"\n" for name in names))
        digest = hashlib.sha256(pin.read_bytes()).hexdigest()
        header = "prefix_sha256,step,time_s,time_lo_s,dt_s,"+",".join(viewer["IR_FIELDS"])+"\n"
        row = digest+",1,1,-1e-19,1,2,0,0,0,0\n"
        def load(text):
            audit.write_text(header+text)
            return viewer["scalar_history"](root,pin,audit)
        replay = load(row)
        def joined(lo,n=2):
            meta = dict(scalars=["step","time_s","time_lo_s","dt_s"],
                        frames=[dict(n=n,s=[k,k,lo,1]) for k in range(3)])
            viewer["join_scalar_history"](meta,replay)
            return meta
        result = joined(-1e-19)
        self.assertEqual(result["ir_replay_id"],hashlib.sha256(audit.read_bytes()).hexdigest())
        self.assertEqual([r["s"][4] for r in result["frames"]],[None,2,None])
        # Exercise the actual packing command and then reopen without the replay inputs.
        index = self.export/"frames.json"
        source = json.loads(index.read_bytes())
        source["scalars"].extend(["time_s","time_lo_s","dt_s"])
        source["frames"][0]["s"].extend([0,0,0])
        source["frames"][1]["s"] = [1,0.1,1,-1e-19,1]
        index.write_text(json.dumps(source))
        with tempfile.TemporaryDirectory() as temp:
            dest = Path(temp)/"packed"
            def pack(output):
                return [sys.executable,"-B",ROOT/"bin/titan","pack-explorer",root,output,
                        "--ir-replay",root,pin,audit]
            subprocess.run(pack(dest),check=True,capture_output=True)
            audit.unlink()
            saved = viewer["Run"](dest,1,info)
            entry = saved.describe()
            frozen = json.loads(saved.read("frames.json",entry["version"]))
            self.assertEqual(entry["ir_replay_id"],result["ir_replay_id"])
            self.assertEqual(frozen["ir_replay_id"],entry["ir_replay_id"])
            self.assertEqual(frozen["frames"][1]["s"][-5:],[2,0,0,0,0])
            audit.write_text(header+row.replace("-1e-19","0"))
            bad_dest = Path(temp)/"bad"
            invalid = subprocess.run(pack(bad_dest),capture_output=True)
            self.assertNotEqual(invalid.returncode,0)
            self.assertIn(b"clocks differ",invalid.stderr)
            self.assertFalse(bad_dest.exists())
            manifest = dest/"snapshot.json"
            changed = json.loads(manifest.read_bytes())
            changed["source"]["ir_replay_id"] = "a"*64
            manifest.write_text(json.dumps(changed))
            with self.assertRaisesRegex(ValueError,"replay identity"):
                viewer["Run"](dest,1,info)
        with self.assertRaisesRegex(ValueError,"clocks"):
            joined(0)
        for bad in ("",row+row,row.replace(digest,"x"),row.replace(",2,",",nan,")):
            with self.assertRaises(ValueError):
                load(bad)
        legacy_header = header
        header = header.rstrip()+",solver_excess\n"
        with self.assertRaisesRegex(ValueError,"Incomplete signed"):
            load(row.rstrip()+",1\n")
        header = header.rstrip()+",excess_gap\n"
        replay = load(row.rstrip()+",1,1\n")
        signed = joined(-1e-19)
        self.assertEqual(signed["frames"][1]["s"][-2:],[1.,1.])
        verify = runpy.run_path(str(ROOT/"scripts/explorer/verify.py"))["replay_values"]
        entry = dict(ir_replay_id=signed["ir_replay_id"],step=2)
        fields, data = verify(root,signed,entry,(pin,audit))
        self.assertEqual(fields,signed["scalars"][4:])
        self.assertEqual(data[1],((1.,-1e-19,1.),signed["frames"][1]["s"][4:]))
        with self.assertRaisesRegex(ValueError,"identity"):
            verify(root,signed,entry,None)
        with self.assertRaisesRegex(ValueError,"outside"):
            verify(root,signed,dict(entry,step=0),(pin,audit))
        with self.assertRaises(ValueError):
            load(row.rstrip()+",1,nan\n")
        header = header.rstrip()+",angular_excess,storage_gap\n"
        replay = load(row.rstrip()+",1,1,0.9,0.1\n")
        enriched = joined(-1e-19)
        self.assertEqual(enriched["frames"][1]["s"][-2:],[0.9,0.1])
        fields, data = verify(root,enriched,dict(ir_replay_id=enriched["ir_replay_id"],step=2),(pin,audit))
        self.assertEqual(fields,enriched["scalars"][4:])
        self.assertEqual(data[1][1],enriched["frames"][1]["s"][4:])
        for bad in ("1,1,-2,3","-2,0,1,1","0,0,0,nan"):
            with self.assertRaises(ValueError):
                load(row.rstrip()+","+bad+"\n")
        header = "prefix_sha256,step,time_s,time_lo_s,dt_s,"+",".join(viewer["IR_COOLING"])+"\n"
        signed_row = digest+",1,1,-1e-19,1,-2,3,0,-1,4\n"
        replay = load(signed_row)
        cooling = joined(-1e-19)
        self.assertEqual(cooling["frames"][1]["s"][4:],[-2.,3.,0.,-1.,4.])
        self.assertEqual(cooling["frames"][2]["s"][4:],[None]*5)
        with self.assertRaises(ValueError):
            load(signed_row.replace(",-2,",",nan,"))
        for extra in ("HD_erg_g_s","evolved_over_replay"):
            with self.assertRaises(ValueError):
                viewer["ir_fields"]([*viewer["IR_COOLING"],extra])
        with self.assertRaises(ValueError):
            viewer["ir_fields"](viewer["IR_COOLING"][:-1])
        inner = viewer["IR_INNER"]
        header = "prefix_sha256,step,time_s,time_lo_s,dt_s,"+",".join(inner)+"\n"
        sample = digest+",1,1,-1e-19,1,100,-2,3\n"
        replay = load(sample)
        with self.assertRaisesRegex(ValueError,"outside"):
            joined(-1e-19)
        result = joined(-1e-19,36)
        self.assertEqual(result["frames"][1]["s"][4:],[100.,-2.,3.])
        self.assertEqual(result["frames"][2]["s"][4:],[None]*3)
        for bad in (inner[1:],inner+viewer["IR_HD"],inner+viewer["IR_COOLING"],inner+viewer["IR_FIELDS"]):
            with self.assertRaises(ValueError):
                viewer["ir_fields"](bad)
        with self.assertRaisesRegex(ValueError,"radius"):
            load(sample+digest+",2,2,0,1,101,-2,3\n")
        names_hd = viewer["IR_HD"]
        header = "prefix_sha256,step,time_s,time_lo_s,dt_s,"+",".join(names_hd)+"\n"
        def hd_row(**override):
            values = dict.fromkeys(names_hd,1.)
            values.update(override)
            return digest+",1,1,-1e-19,1,"+",".join(map(str,values.values()))+"\n"
        replay = load(hd_row(centre_fit_erg_g_s=-1))
        result = joined(-1e-19)
        self.assertEqual(result["frames"][1]["s"][4+names_hd.index("centre_fit_erg_g_s")],-1)
        self.assertEqual(result["frames"][2]["s"][4:],[None]*len(names_hd))
        for bad in ({"tau_bound":2},{"upper_J":2},{"centre_relax_s":2},{"tau_9_bound":-1},
                    {"centre_HD_cm3":-1},{"slow_shell":1.5},{"max_relax_s":float("nan")}):
            with self.assertRaises(ValueError):
                load(hd_row(**bad))
        for names_bad in (names_hd[1:],names_hd+viewer["IR_COOLING"],names_hd+viewer["IR_FIELDS"]):
            with self.assertRaises(ValueError):
                viewer["ir_fields"](names_bad)
        replay = load(hd_row(slow_shell=3))
        with self.assertRaisesRegex(ValueError,"outside"):
            joined(-1e-19)
        header = legacy_header
        (root/names[-1]).write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError,"pinned"):
            load(row)

    def test_radiation_replay_binding(self):
        run = viewer["Run"](self.run_dir, 1, info)
        original = run.describe()
        row = dict(step=2,time_s=1.,dt_s=0.5,err_est=0.25)
        run.replay = dict(sha256="e"*64,provenance=original["provenance_id"],rows=[row])
        current = run.describe()
        self.assertEqual(current["radiation_replay_id"],"e"*64)
        self.assertNotEqual(original["version"],current["version"])
        self.assertEqual(original["binary_version"],current["binary_version"])
        def join(step=2, time=1., dt=0.5, estimate=0.25, mode="trbdf2"):
            meta = dict(scalars=["step","time_s","dt_s","error_estimate"],
                        frames=[dict(s=[step,time,dt,estimate])])
            run.join_replay(meta,{step:mode})
            return meta["radiation_replay"]
        self.assertEqual(join(),run.replay)
        for change in (dict(step=3),dict(time=2),dict(dt=0.3),dict(estimate=0.1),dict(mode="be")):
            with self.subTest(change=change), self.assertRaises(ValueError):
                join(**change)
        run.replay["provenance"] = "a"*64
        with self.assertRaisesRegex(ValueError,"provenance"):
            join()

    def test_replay_types_are_independent(self):
        run = viewer["Run"](self.run_dir,1,info)
        initial = run.describe()
        interval = dict(step=2,time_s=1.,dt_s=0.5,err_est=0.25)
        run.heat = dict(sha256="1"*64,provenance=initial["provenance_id"],interval=interval,
                        zone=1,rows=[dict(shell=1,heat_erg=-1.)])
        current = run.describe()
        self.assertEqual(current["heat_replay_id"],"1"*64)
        self.assertNotIn("radiation_replay_id",current)
        self.assertNotEqual(current["version"],initial["version"])
        self.assertEqual(current["binary_version"],initial["binary_version"])
        run.replay = dict(sha256="2"*64,provenance=initial["provenance_id"],rows=[interval])
        def frame():
            return dict(scalars=["step","time_s","dt_s","error_estimate"],
                        frames=[dict(s=[2,1.,0.5,0.25])])
        data = frame()
        run.join_replay(data,{2:"trbdf2"})
        run.join_replay(data,{2:"trbdf2"},heat=True)
        self.assertEqual(data["heat_replay"],run.heat)
        self.assertEqual(data["radiation_replay"],run.replay)
        for key in interval:
            run.heat["interval"] = dict(interval,**{key:99})
            with self.subTest(key=key),self.assertRaises(ValueError):
                run.join_replay(frame(),{2:"trbdf2"},heat=True)
        run.heat["interval"] = interval
        with self.assertRaisesRegex(ValueError,"disagree"):
            run.join_replay(frame(),{2:"be_fallback"},heat=True)
        run.heat["provenance"] = "3"*64
        with self.assertRaisesRegex(ValueError,"provenance"):
            run.join_replay(frame(),{2:"trbdf2"},heat=True)

    def test_heat_requires_selected_managed_run(self):
        with self.assertRaisesRegex(ValueError,"distinct selected"):
            server([self.run_dir],0,info,heat_replays=[(self.export,Path("bad"),Path("bad"))])

    def test_radiation_replay_requires_explicit_run(self):
        with self.assertRaisesRegex(ValueError,"distinct selected"):
            server([self.run_dir],0,info,replays=[(self.export,Path("bad"),Path("bad"))])

    def test_initial_snapshot_without_step_ledgers(self):
        verify = runpy.run_path(str(ROOT / "scripts/explorer/verify.py"))["verify"]
        root = self.run_dir
        (root / "conservation.csv").unlink()
        (root / "diagnostics.csv").write_text("step,t_yr\n0,0\n")
        index = self.export / "frames.json"
        meta = json.loads(index.read_text())
        meta["frames"].pop()
        index.write_text(json.dumps(meta))
        (self.export / "frames.f32").write_bytes(struct.pack("<ff",1,2))
        self.assertEqual(verify(self.url, "run1", root)["profile_bytes"], 8)
        (root / "diagnostics.csv").write_text("step,t_yr\n0,1\n")
        with self.assertRaisesRegex(ValueError, "Local diagnostics"):
            verify(self.url, "run1", root)
        (root / "diagnostics.csv").write_text("step,t_yr\n0,0\n1,0.1\n")
        self.publish(1)
        with self.assertRaises(FileNotFoundError):
            verify(self.url, "run1", root)

    def test_full_cloud_audit(self):
        check = runpy.run_path(str(ROOT / "scripts/explorer/verify.py"))
        root = self.run_dir
        self.publish(1)
        (root / "diagnostics.csv").write_text(
            "step,t_yr,time_s,dt_s\n0,0,0,1\n1,0.1,10,10\n2,0.")
        (root / "solver.csv").write_text(
            "step,time_s,dt_s,newton,gmres,error_estimate,rejected_newton,rejected_error\n"
            "1,10,10,3,4,0.1,0,0\n")
        (root / "conservation.csv").write_text(
            "step,dE_tot,flux_work,src_net,imbalance,rel_imbalance,h2_escaped_erg,h2_held_erg\n"
            "1,10,-5,4,1,0.1,2,3\n")
        result = check["verify"](self.url+"?run=run1", "run1", root)
        self.assertEqual((result["frames"], result["profile_bytes"]), (2, 16))
        entry = self.entry()
        meta = json.loads(self.get("data/run1/frames.json?v=" + entry["version"]))
        meta["frames"][-1]["s"][-1] = 0.4
        with self.assertRaisesRegex(ValueError, "imbalance_per_h2 differs at step 1"):
            check["check_index"](root, meta, entry)
        binary = (self.export / "frames.f32").read_bytes()
        for bad in (binary[:-1], binary+b"x", b"x"+binary[1:]):
            with self.subTest(length=len(bad)), self.assertRaises(ValueError):
                check["check_profiles"](root, BytesIO(bad), len(binary))
        (root / "diagnostics.csv").write_text(
            "step,t_yr,time_s,dt_s\n0,0,0,1\n1,0.1,11,10\n")
        with self.assertRaisesRegex(ValueError, "Solver clock"):
            check["verify"](self.url, "run1", root)

    def test_continuum_steps(self):
        root = self.run_dir
        path = root/"radiation_budget.csv"
        header = "step,dt_s,centre_group1_erg,signed_erg,absolute_erg,shell,group,relative,gross_erg,energy_erg\n"
        row = "1,10,-1,2,4,1,1,0.5,3,6\n"
        self.publish(1)
        index = self.export/"frames.json"
        meta = json.loads(index.read_text())
        meta["fields"][1][0] = "logE_1"
        meta["scalars"].append("dt_s")
        for frame in meta["frames"]:
            frame["s"].append(10)
        index.write_text(json.dumps(meta))
        (root/"diagnostics.csv").write_text("step,t_yr,dt_s,time_s\n0,0,10,0\n1,0.1,10,10\n")
        (root/"solver.csv").write_text(
            "step,time_s,dt_s,mode,newton,gmres,error_estimate,rejected_newton,rejected_error\n"
            "1,10,10,trbdf2,3,4,0.1,0,0\n")
        (root/"conservation.csv").write_text(
            "step,dE_tot,flux_work,src_net,imbalance,rel_imbalance,h2_escaped_erg,h2_held_erg\n"
            "1,10,-5,4,1,0.1,2,3\n")
        def sample():
            data = json.loads(self.get("data/run1/frames.json?v="+self.entry()["version"]))
            return dict(zip(data["scalars"],data["frames"][-1]["s"],strict=True))
        path.write_text(header+row.rstrip())
        v = self.entry()["version"]
        self.assertIsNone(sample()["radiation_relative"])
        path.write_text(header+row)
        self.assertNotEqual(self.entry()["version"],v)
        self.assertEqual(sample()["radiation_relative"],.5)
        verify = runpy.run_path(str(ROOT/"scripts/explorer/verify.py"))["verify"]
        self.assertEqual(verify(self.url,"run1",root)["frames"],2)
        # The same Julia output is readable without a supervisor. It
        # carries no source identity. An explicit export remains isolated.
        (root/"provenance.json").unlink()
        for name in ("latest.toml","boundary.toml","config.toml"):
            (root/name).touch()
        raw = viewer["Run"](root,2,info)
        self.assertFalse(raw.managed)
        self.assertIn("provenance unavailable",raw.describe()["label"])
        self.assertNotIn("provenance_id",raw.describe())
        self.assertIn("radiation_relative",json.loads(raw.read("frames.json",raw.version()))["scalars"])
        bare = viewer["Run"](self.export,3,info)
        self.assertNotIn("radiation_relative",json.loads(bare.read("frames.json",bare.version()))["scalars"])
        (root/"provenance.json").write_text(json.dumps(dict(
            git="a"*40,args=["replay","bounce"],files={"Project.toml":"abc"})))
        path.write_text(header+row.replace("0.5,3,6","Inf,3,0"))
        r = sample()
        self.assertIsNone(r["radiation_relative"])
        self.assertEqual(r["radiation_energy_erg"],0.)
        path.write_text(header+"1,10,0,0,0,missing,missing,missing,missing,missing\n")
        self.assertIsNone(sample()["radiation_shell"])
        for bad in (row+row,row.replace("10","11"),row.replace("0.5","0.6"),
                    row.replace("1,1,0.5","1,2,0.5"),row.replace("1,1,0.5","2,1,0.5")):
            path.write_text(header+bad)
            with self.assertRaises(HTTPError) as conflict:
                sample()
            self.assertEqual(conflict.exception.code,409)

    def test_cloud_checkpoint_interval(self):
        check = runpy.run_path(str(ROOT/"scripts/explorer/verify.py"))["check_profiles"]
        names = ["logT","logrho","logr_o","logm_o","xHp","xH2","xHep","xHepp","xDp","xHD","logXD","logXHe3"]
        abundances = [i/16 for i in range(1,7)]
        state = dict(Y_nuc_2=[.005],Y_nuc_3=[1e-6/3],T=[1000.],rho=[1.6735575e-24],r=[0.,6.957e10],m=[0.,1.98847e30])
        state.update({f"x_chem_{i}":[v] for i,v in enumerate(abundances,1)})
        raw = struct.pack("<12f",3.,math.log10(state["rho"][0]),0.,-3.,*abundances,-2.,-6.)
        t = 137410661507674.42
        data = bytes(len(raw))+raw+bytes(len(raw))
        (self.export/"frames.f32").write_bytes(data)
        meta = dict(scalars=["step","time_s","time_lo_s","T_c","logn_c"],
                    fields=[[k,""] for k in names],
                    frames=[dict(n=1,off=i*len(raw),s=[i+10,t,i*.001,1000.,0.]) for i in range(3)])
        def verify(clock=(t,.001),snapshot=state,span=(11,11)):
            with patch("compare_cloud_states.read",return_value=("cfg",clock,snapshot)) as read:
                check(self.run_dir,BytesIO(data),len(data),meta=meta,checkpoints=span)
                read.assert_called_once_with(self.run_dir/"ck/ck_000000011.h5",precise=True)
        verify()
        with self.assertRaisesRegex(ValueError,"logXD"):
            verify(snapshot=dict(state,Y_nuc_2=[.01]))
        with self.assertRaisesRegex(ValueError,"clock"):
            verify(clock=(t,.002))
        with self.assertRaisesRegex(ValueError,"xHD"):
            verify(snapshot=dict(state,x_chem_6=[0.]))
        with self.assertRaisesRegex(ValueError,"logm_o"):
            verify(snapshot=dict(state,m=[0.,1.98847e31]))
        with self.assertRaisesRegex(ValueError,"Central"):
            verify(snapshot=dict(state,T=[1000.00001]))
        with self.assertRaisesRegex(ValueError,"outside"):
            verify(span=(10,13))

    def test_verified_midpoints(self):
        check = runpy.run_path(str(ROOT/"scripts/explorer/verify.py"))["midpoint_columns"]
        stats = dict(mode="trbdf2",dt_s="2",rejected_error="1",rejected_newton="0")
        first = dict(check="1",dt_s="4",fraction=".03",limit=".02",retry="true")
        final = dict(check="2",dt_s="2",fraction=".02",limit=".02",retry="false")
        self.assertEqual(check(stats,[first,final]),(4.,1))
        self.assertEqual(check(stats,[dict(first,fraction="0",retry="false"),final]),(4.,0))
        self.assertEqual(check(stats,[final]),(None,None))
        self.assertEqual(check(dict(stats,rejected_newton="1"),[first,final]),(None,None))
        for bad in (dict(first,dt_s="2"),dict(first,check="2"),dict(first,retry="false")):
            with self.assertRaises(ValueError):
                check(stats,[bad,final])

    def test_stage_energy_quadrature(self):
        check = runpy.run_path(str(ROOT / "scripts/explorer/verify.py"))["check_stage_energy"]
        stats = dict(mode="be_fallback",dt_s="2",step="3")
        budget = dict(h2_held_erg="-4",h2_escaped_erg="10")
        parts = dict(endpoint=dict(held_erg_s="-2",escaped_erg_s="5"))
        check(stats,budget,parts)
        stats["mode"] = "trbdf2"
        parts["midpoint"] = dict(held_erg_s="-2",escaped_erg_s="5")
        check(stats,budget,parts)
        parts["midpoint"]["held_erg_s"] = "2"
        with self.assertRaisesRegex(ValueError,"held stage energy"):
            check(stats,budget,parts)

    def test_line_stages_and_restart(self):
        root = self.run_dir
        solver = root / "solver.csv"
        stages = root / "h2_stages.csv"
        solver.write_text("step,time_s,dt_s,mode,newton,gmres,error_estimate,rejected_newton,rejected_error,h2_transfers,h2_reuses\n"
                          "1,10,10,be,3,4,0.1,0,0,2,0\n2,20,10,trbdf2,7,8,0.3,1,0,9,2\n")
        head = ("step,stage,solves,held_erg_s,escaped_erg_s,relative,thermal\n"
                "1,endpoint,1,-4,-5,0.1,0.2\n")
        mid = "2,midpoint,2,5,6,0.3,0.4\n"
        end = "2,endpoint,3,7,8,0.5,0.6\n"
        stages.write_text(head + mid + end[:11])

        def read():
            path = "data/run1/frames.json?v=" + self.entry()["version"]
            meta = json.loads(self.get(path))
            return [dict(zip(meta["scalars"],f["s"],strict=True)) for f in meta["frames"]]

        old = self.entry()["version"]
        initial, partial = read()
        self.assertIsNone(initial["h2_transfers"])
        self.assertEqual(partial["h2_reuses"],2)
        self.assertIsNone(partial["h2_midpoint_relative"])
        self.assertIsNone(partial["h2_endpoint_thermal"])
        stages.write_text(head + mid + end)
        self.assertNotEqual(old,self.entry()["version"])
        with self.assertRaises(HTTPError) as changed:
            self.get("data/run1/frames.json?v=" + old)
        self.assertEqual(changed.exception.code,409)
        _, full = read()
        self.assertEqual(full["h2_transfers"],9)
        self.assertEqual(full["h2_midpoint_relative"],0.3)
        self.assertEqual(full["h2_endpoint_thermal"],0.6)
        self.assertEqual(full["h2_endpoint_solves"],3)
        self.assertNotIn("h2_endpoint_predictions",full)
        # New ledgers add work from accepted stages. Hide both stages
        # while the endpoint row is still being published.
        extra = ",newton,gmres,predictions,first_thermal,thermal_zone"
        heading,first = head.splitlines()
        prefix = heading+extra+"\n"+first+",3,4,0,0.3,1\n"+mid.rstrip()+",3,4,0,0.8,1\n"
        complete = prefix+end.rstrip()+",4,4,1,0.9,1\n"
        stages.write_text(complete[:-2])
        self.assertIsNone(read()[1]["h2_midpoint_newton"])
        stages.write_text(complete)
        extended = read()[1]
        self.assertEqual(extended["h2_midpoint_newton"],3)
        self.assertEqual(extended["h2_endpoint_predictions"],1)
        self.assertEqual(extended["h2_endpoint_first_thermal"],0.9)
        self.assertEqual(extended["h2_endpoint_thermal_zone"],1)
        for bad in (complete.replace(",gmres,predictions,",",gmres,"),
                    complete.replace("0.9,1","0.9"),complete.replace("0.9,1","0.9,1,1"),
                    complete.replace("0.9,1","nan,1"),complete.replace("0.9,1","0.9,2"),
                    complete.replace("0.9,1","0.9,0"),complete.replace("4,4,1,","4,4,3,")):
            stages.write_text(bad)
            with self.assertRaises(HTTPError) as invalid:
                read()
            self.assertEqual(invalid.exception.code,409)
        # Truncation on resume, followed by a one-stage fallback at the same step.
        stages.write_text(head)
        self.assertIsNone(read()[1]["h2_endpoint_solves"])
        solver.write_text(solver.read_text().replace("trbdf2","be_fallback"))
        stages.write_text(head + end)
        _, resumed = read()
        self.assertIsNone(resumed["h2_midpoint_solves"])
        self.assertEqual(resumed["h2_endpoint_held_erg_s"],7)
        self.publish(1)
        _, first = read()
        self.assertIsNone(first["h2_midpoint_solves"])
        self.assertEqual(first["h2_endpoint_escaped_erg_s"],-5)
        self.assertEqual(first["h2_reuses"],0)
        with self.assertRaises(HTTPError) as private:
            self.get("data/run1/h2_stages.csv")
        self.assertEqual(private.exception.code,404)

    def test_mismatched_solver_clock_and_duplicate_stages(self):
        meta = dict(scalars=["step","time_s","dt_s"],frames=[dict(s=[4,40,10])])
        path = self.run_dir / "solver.csv"
        path.write_text("step,time_s,dt_s,gmres\n4,39,10,7\n")
        with self.assertRaisesRegex(ValueError,"clocks differ"):
            viewer["join_steps"](meta,path,("gmres",))
        line = "4,endpoint,1,1,1,0,0\n"
        path.write_text("step,stage,solves,held_erg_s,escaped_erg_s,relative,thermal\n"+line+line)
        with self.assertRaisesRegex(ValueError,"unexpected H₂ stages"):
            viewer["join_stages"](meta,path,{4:"be"})

    def test_gas_epoch_comes_from_the_initial_recipe(self):
        path = self.run_dir / "provenance.json"
        meta = json.loads(path.read_bytes())
        self.assertNotIn("gas_epoch", self.entry())  # replay
        for recipe, epoch in (("z19", "z = 19"), ("abn02", "red (+9 Myr)"), ("eulerian", "red (+9 Myr)")):
            meta["args"] = ["run", recipe]
            path.write_text(json.dumps(meta))
            entry = self.entry()
            self.assertEqual(entry["gas_epoch"], epoch)
            self.assertIn(epoch, entry["label"])

    def test_branch_requires_selected_parent_and_matching_pinned_checkpoint(self):
        parent = self.run_dir
        child = parent/"child"
        file = "ck_000000003.h5"
        for folder in (parent/"ck",child/"parent"/"ck"):
            folder.mkdir(parents=True)
            (folder/file).write_bytes(b"checkpoint")
        meta = dict(git="a"*40, args=["branch","/private/location"], files={},
                    parent_provenance_sha256=self.entry()["provenance_id"],
                    parent=dict(step=3,file=file,sha256=hashlib.sha256(b"checkpoint").hexdigest()))
        (child/"provenance.json").write_text(json.dumps(meta))
        (child/"status.toml").write_text('state = "running"\nstep = 4\n')
        config = (b"[microphysics]\nx_primordial = 0.74\n"
                  b"[hydro]\ncompensated_density = true\n"
                  b"[radiation]\ntransient_ir = true\nmatched_ir = true\nir_rings = 2\ncompensated_exchange = true\n"
                  b"[solver]\ndterr_rtol = 0.00125\nprecond_lw = true\ncorrect_thermal_groups = true\n"
                  b"compensated_atomic_lines = true\n")
        (child/"config.toml").write_bytes(config)
        (child/"latest.toml").write_text(f'config = "{hashlib.sha256(config).hexdigest()}"\n')
        a,b = (viewer["Run"](p,i,info) for i,p in enumerate((parent,child),11))
        catalog = viewer["run_catalog"]
        entry = catalog([b,a])[0]
        self.assertEqual((entry["parent_run"],entry["parent_step"]),("run11",3))
        self.assertTrue(entry["transient_ir"])
        self.assertTrue(entry["matched_ir"])
        self.assertEqual(entry["ir_rings"],2)
        self.assertTrue(entry["compensated_exchange"])
        self.assertTrue(entry["compensated_density"])
        self.assertIn("compensated radiation exchange",entry["label"])
        self.assertIn("compensated density",entry["label"])
        self.assertTrue(entry["precond_lw"])
        self.assertIn("LW angular preconditioner",entry["label"])
        self.assertTrue(entry["compensated_atomic_lines"])
        self.assertIn("atomic line precision trial",entry["label"])
        self.assertTrue(entry["correct_thermal_groups"])
        self.assertIn("thermal group correction",entry["label"])
        self.assertEqual(entry["dterr_rtol"],.00125)
        self.assertEqual(entry["x_primordial"],.74)
        self.assertIn("time rtol 0.00125",entry["label"])
        self.assertNotIn("thermal_trials_this_process",entry)
        status = child/"status.toml"
        initial = status.read_text()
        for n in (-1,4,True,2):
            status.write_text(initial+f"thermal_trials_this_process = 3\nthermal_accepted_this_process = {str(n).lower()}\n")
            current = catalog([a,b])[1]
            if n==2:
                self.assertEqual(current["thermal_accepted_this_process"],2)
                self.assertIn("2/3 accepted this process",current["label"])
            else:
                self.assertNotIn("thermal_trials_this_process",current)
        self.assertNotIn("/private",json.dumps(entry))
        self.assertNotIn("_branch",entry)
        for selection in ([b],[a,a,b]):
            self.assertNotIn("parent_run",catalog(selection)[-1])
        for path in (parent/"ck"/file,child/"parent"/"ck"/file):
            path.write_bytes(b"changed")
            self.assertNotIn("parent_run",catalog([a,b])[1])
            path.write_bytes(b"checkpoint")
        (child/"config.toml").write_bytes(config+b"# changed")
        self.assertNotIn("transient_ir",catalog([a,b])[1])
        self.assertNotIn("matched_ir",catalog([a,b])[1])
        for key in ("ir_rings","compensated_exchange","compensated_density"):
            self.assertNotIn(key,catalog([a,b])[1])
        self.assertNotIn("precond_lw",catalog([a,b])[1])
        self.assertNotIn("compensated_atomic_lines",catalog([a,b])[1])
        self.assertNotIn("correct_thermal_groups",catalog([a,b])[1])
        self.assertNotIn("dterr_rtol",catalog([a,b])[1])
        self.assertNotIn("x_primordial",catalog([a,b])[1])
        self.assertNotIn("thermal_trials_this_process",catalog([a,b])[1])
        meta["parent"]["file"] = "../"+file
        (child/"provenance.json").write_text(json.dumps(meta))
        self.assertNotIn("parent_run",catalog([a,b])[1])

    def test_transient_label_is_explicit(self):
        path = self.run_dir/"provenance.json"
        meta = json.loads(path.read_bytes())
        for flag in ([],["--transient-ir"],["--matched-ir"],["--matched-ir","--transient-ir"]):
            meta["args"] = ["run","eulerian",*flag]
            path.write_text(json.dumps(meta))
            entry = self.entry()
            self.assertEqual(entry["label"].count("time-dependent IR"),int(bool(flag)))
            self.assertEqual(bool(entry.get("matched_ir")),"--matched-ir" in flag)
            self.assertEqual("matched face power" in entry["label"],"--matched-ir" in flag)

    def test_cloud_control_label_requires_saved_status(self):
        self.assertNotIn("convection off",self.entry()["label"])
        status = self.run_dir/"status.toml"
        for value in ("false","true"):
            status.write_text(f'state = "running"\nstep = 3\nconvection_enabled = {value}\n')
            self.assertEqual("convection off" in self.entry()["label"],value=="false")

    def test_cia_is_unknown_for_legacy_exports(self):
        self.assertNotIn("h2_cia",self.entry())
        for value in ("false","true"):
            (self.run_dir/"status.toml").write_text(f'state = "running"\nstep = 3\nh2_cia = {value}\n')
            entry = self.entry()
            self.assertIs(entry["h2_cia"],value=="true")
            self.assertEqual(" · CIA" in entry["label"],value=="true")

    def test_figure_two_points_require_identified_inputs(self):
        import hashlib
        path = self.run_dir/"provenance.json"
        meta = json.loads(path.read_bytes())
        table = "data/abn02_red_fig2.csv"
        for name in (table,"configs/popiii_default.toml"):
            meta["files"][name] = hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
        def reference():
            path.write_text(json.dumps(meta))
            version=self.entry()["version"]
            return json.loads(self.get("data/run1/frames.json?v="+version)).get("abn02")
        self.assertIsNone(reference())
        meta["args"] = ["run","eulerian"]
        ref=reference()
        self.assertEqual(ref["epoch"],"red")
        self.assertEqual(ref["sha256"],meta["files"][table])
        later = ref["next"]
        self.assertEqual((later["epoch"],later["nominal_yr"]),("third",300000))
        self.assertEqual(later["curves"]["u"][-2:],[[4.29374,-1.64663],[4.29374,-1.69868]])
        self.assertEqual(len(later["radius"]["logrho"]),57)
        self.assertNotIn("red_density",self.entry())
        meta["args"].append("--red-density")
        ref=reference()
        self.assertTrue(self.entry()["red_density"])
        self.assertIn("integrated red density",self.entry()["label"])
        a,b=ref["radius"]["logrho"],ref["radius"]["logm"]
        self.assertEqual((len(a),len(b)),(49,52))
        self.assertAlmostEqual(10**a[0][0]*6.957e10/3.08567758149e18,10**-5.99673,places=16)
        self.assertAlmostEqual(10**a[0][1]/(1.22*1.6735575e-24*10**5.81065),1.)
        self.assertAlmostEqual(10**b[-1][0]*6.957e10/3.08567758149e18,10**2.30268)
        self.assertEqual(b[-1][1],4.63247)
        v=ref["curves"]["u"]
        self.assertEqual(len(v),47)
        self.assertEqual(min(v,key=lambda pt:pt[1]),[3.52458,-1.78858])
        self.assertEqual(max(ref["curves"]["logT"],key=lambda pt:pt[1]),[3.84614,3.04851])
        self.assertAlmostEqual(10**ref["curves"]["xH2"][0][1],10**-2.8536/0.75)
        blue = "data/abn02_z19_fig2.csv"
        meta["files"][blue] = hashlib.sha256((ROOT/blue).read_bytes()).hexdigest()
        meta["args"] = ["run","z19"]
        later = reference()["next"]
        self.assertEqual((later["epoch"],later["nominal_yr"]),("red",9000000))
        self.assertEqual(later["curves"],ref["curves"])
        meta["args"] = ["run","eulerian"]
        meta["files"][table]="b"*64
        self.assertIsNone(reference())

    def test_nested_grid_is_identified_by_the_fresh_run_arguments(self):
        path = self.run_dir / "provenance.json"
        meta = json.loads(path.read_bytes())
        for args in (["--core-cells","2","--bisect-log=35"],["--core-cells=2","--bisect-log","35"]):
            meta["args"] = ["run","z19","--cloud-msun","20000",*args]
            path.write_text(json.dumps(meta))
            entry = self.entry()
            self.assertEqual((entry["core_cells"],entry["bisect_log"]),(2,35))
            self.assertIn("first 35 log shells bisected",entry["label"])
            self.assertIn("20,000 M☉",entry["label"])
        meta["args"] = ["run","z19","--core-cells","1"]
        path.write_text(json.dumps(meta))
        entry = self.entry()
        self.assertNotIn("core_cells",entry)
        self.assertNotIn("bisect_log",entry)

    def test_initial_pressure_fit_label(self):
        path = self.run_dir / "provenance.json"
        meta = json.loads(path.read_bytes())
        for args in ([],["--support-msun","72"],["--support-msun=72"]):
            meta["args"] = ["run","z19",*args]
            path.write_text(json.dumps(meta))
            self.assertEqual("fitted core" in self.entry()["label"],bool(args))

    def test_line_budget(self):
        (self.run_dir / "conservation.csv").write_text(
            "step,dE_tot,flux_work,src_net,imbalance,rel_imbalance,h2_escaped_erg,h2_held_erg\n"
            "2,15,-6,10,-1,0.02,13,14\n3,17")
        meta = json.loads(self.get("data/run1/frames.json?v=" + self.entry()["version"]))
        self.assertEqual(meta["scalars"][-5:-3], ["h2_escaped_erg","h2_held_erg"])
        self.assertEqual(meta["frames"][0]["s"][-5:], [None]*5)
        self.assertEqual(meta["frames"][1]["s"][-5:], [13,14,None,None,None])

    def test_line_prefix_uses_unsampled_steps_and_branch_origin(self):
        path = self.run_dir / "conservation.csv"
        path.write_text(
            "step,dE_tot,flux_work,src_net,imbalance,rel_imbalance,h2_escaped_erg,h2_held_erg\n"
            "31,0,0,0,1e18,0,0,0\n32,0,0,0,1,0,-3,-3\n33,0,0,0,-1e18,0,5,5\n34,17")
        def prefix(steps):
            meta = dict(scalars=["step"],frames=[dict(s=[i]) for i in steps])
            viewer["join_steps"](meta,path,viewer["LEDGERS"][path.name])
            return [row["s"][-3:] for row in meta["frames"]]
        self.assertEqual(prefix([30,31,33]),[[None]*3,[1e18,0,None],[1,8,0.125]])
        self.assertEqual(prefix([30,32])[-1],[1e18,3,float(10**18/3)])
        path.write_text(path.read_text().replace(",1,0,-3,",",nan,0,-3,"))
        self.assertEqual(prefix([30,33])[-1],[None]*3)

    def test_exact_join_and_rewind(self):
        initial = self.entry()
        self.assertEqual(initial["status"], "unverified")
        self.assertIn("replay bounce", initial["label"])
        url = "data/run1/frames.json?v="
        meta = json.loads(self.get(url + initial["version"]))
        self.assertEqual(meta["frames"][0]["s"][2:], [None] * 5)
        self.assertEqual(meta["frames"][1]["s"][2:], [15,-6,10,-1,0.02])
        self.publish(1)
        for file in ("frames.json", "frames.f32"):
            with self.assertRaises(HTTPError) as err:
                self.get("data/run1/" + file + "?v=" + initial["version"])
            self.assertEqual(err.exception.code, 409)
        new = self.entry()
        self.assertEqual(new["step"], 1)
        self.assertEqual(json.loads(self.get(url+new["version"]))["frames"][-1]["s"][-2], 1)

    def test_start_resume_and_failed_states(self):
        root = self.run_dir
        (root / "status.toml").write_text('state = "step_budget"\nstep = 2\nupdated = 1.0\n')
        self.assertEqual(self.entry()["status"], "step_budget")
        lock = root / ".writer"
        lock.write_text(f"{os.uname().nodename} {os.getpid()}\n")
        self.assertEqual(self.entry()["status"], "starting")
        (root / "status.toml").write_text(
            f'state = "running"\nupdated = {lock.stat().st_mtime + 1}\n')
        self.assertEqual(self.entry()["status"], "unverified")  # no worker PID
        lock.unlink()
        (root / "failure.json").write_text("{}")
        self.assertEqual(self.entry()["status"], "failed")

    def test_paused_local_worker_and_resume(self):
        root = self.run_dir
        lock = root / ".writer"
        lock.write_text(f"{os.uname().nodename} {os.getpid()}\n")
        status = root / "status.toml"
        with subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"]) as worker:
            try:
                def record(pid):
                    status.write_text(f'state="running"\nupdated={lock.stat().st_mtime + 1}\npid={pid}\n')

                record(os.getpid())  # real PID, wrong parent
                self.assertEqual(self.entry()["status"], "unverified")
                record(worker.pid)
                before = self.entry()
                self.assertEqual(before["status"], "running")
                worker.send_signal(signal.SIGSTOP)
                _, state = os.waitpid(worker.pid, os.WUNTRACED)
                self.assertTrue(os.WIFSTOPPED(state))
                paused = self.entry()
                self.assertEqual(paused["status"], "paused")
                self.assertEqual(paused["version"], before["version"])
                self.assertNotIn("pid", paused)
                self.assertNotIn("owner", paused)
                worker.send_signal(signal.SIGCONT)
                for _ in range(100):
                    if self.entry()["status"] == "running":
                        break
                    time.sleep(.01)
                self.assertEqual(self.entry()["status"], "running")
            finally:
                worker.kill()
        self.assertEqual(self.entry()["status"], "unverified")

    def test_perf_only_refresh_can_reuse_profiles(self):
        before = self.entry()
        (self.export / "perf.csv").write_text("step,wall_s\n1,1.0\n")
        after = self.entry()
        self.assertNotEqual(before["version"], after["version"])
        self.assertEqual(before["binary_version"], after["binary_version"])

    def test_funnel_preserves_existing_routes(self):
        state = dict(BackendState="Running", Self={"DNSName":"test.example."})
        for route in ({"TCP":{"10000":{}}}, {"Web":{"test.example:10000":{}}},
                      {"Foreground":{"id":{"TCP":{"10000":{}}}}}):
            with patch("subprocess.check_output", side_effect=[json.dumps(state),json.dumps(route)]):
                with self.assertRaisesRegex(ValueError, "occupied"):
                    viewer["funnel_host"]()
        with patch("subprocess.check_output", side_effect=[json.dumps(state),'{"TCP":{"443":{}}}']):
            self.assertEqual(viewer["funnel_host"](),"test.example:10000")
        with patch("subprocess.check_output", return_value='{"BackendState":"NeedsLogin"}'):
            with self.assertRaisesRegex(ValueError, "Sign in"):
                viewer["funnel_host"]()

    def test_funnel_stops_with_viewer(self):
        guard = runpy.run_path(str(ROOT / "scripts/explorer/funnel_guard.py"))["guard"]
        with server([self.run_dir],0,info) as http:
            with (patch("subprocess.Popen") as start, patch("os.killpg") as stop,
                  patch("select.select",return_value=([sys.stdin],[],[]))):
                child = start.return_value.__enter__.return_value
                child.poll.return_value = None
                guard(http.socket,"/titan-test")
                start.assert_called_once_with(["tailscale","funnel","--https=10000",
                    "--set-path=/titan-test/",f"http://127.0.0.1:{http.server_port}"],start_new_session=True)
                stop.assert_called_once_with(child.pid,signal.SIGTERM)

    def test_abrupt_viewer_exit(self):
        # Fake client in a disposable PATH. No contact with the user's tailnet.
        client = self.run_dir / "tailscale"
        client.write_text(f"""#!{sys.executable}
import signal, time
from pathlib import Path
def stop(*_):
    Path("stopped").touch()
    raise SystemExit
signal.signal(signal.SIGTERM,stop)
Path("started").touch()
time.sleep(12)
""")
        client.chmod(0o700)
        script = """
import runpy, sys
from http.server import HTTPServer, BaseHTTPRequestHandler
serve = runpy.run_path(sys.argv[1])['serve_funnel']
with HTTPServer(('127.0.0.1',0),BaseHTTPRequestHandler) as http:
    serve(http,'test.example:10000','/titan-test')
"""
        def wait_for(marker):
            for _ in range(150):
                if (self.run_dir/marker).exists():
                    return
                time.sleep(0.02)
            self.fail(f"Mock Funnel client never {marker}")

        with subprocess.Popen([sys.executable,"-I","-c",script,viewer["__file__"]],
                              cwd=self.run_dir, env={**os.environ,"PATH":str(self.run_dir)},
                              stdout=subprocess.DEVNULL) as process:
            try:
                wait_for("started")
            finally:
                process.kill()
                process.wait()
            wait_for("stopped")

    def test_proxy_mount(self):
        proxy = "test.example:10000"
        with server([self.run_dir],0,info,proxy_host=proxy,prefix="/titan-test") as http:
            thread = threading.Thread(target=http.serve_forever,args=(0.01,))
            thread.start()
            try:
                base = f"http://127.0.0.1:{http.server_port}"
                for path in ("/data/runs.json","/titan-test/data/runs.json"):
                    with urlopen(Request(base+path,headers={"Host":proxy}),timeout=3) as response:
                        self.assertEqual(json.load(response)["runs"][0]["step"],2)
                        self.assertEqual(response.headers["Referrer-Policy"],"no-referrer")
                with self.assertRaises(HTTPError) as err:
                    urlopen(Request(base+"/",headers={"Host":"wrong.example"}),timeout=3)
                self.assertEqual(err.exception.code,403)
            finally:
                http.shutdown()
                thread.join()

    def test_only_selected_data_are_read(self):
        def state():
            return {p:(p.read_bytes(),p.stat().st_mtime_ns)
                    for p in self.run_dir.rglob("*") if p.is_file()}
        initial = state()
        self.assertIn(b"Titan.jl", self.get(""))
        self.get("data/run1/frames.f32?v=" + self.entry()["version"])
        for key in ("provenance.json", "ck/state.h5", "../status.toml","conservation.csv"):
            with self.assertRaises(HTTPError) as err:
                self.get("data/run1/" + key)
            self.assertEqual(err.exception.code, 404)
        self.assertEqual(initial, state())


if __name__ == "__main__":
    unittest.main()
