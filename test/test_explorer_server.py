"""Read-only explorer snapshot checks. Run with python3 -B test/test_explorer_server.py."""
import json
import os
import runpy
import struct
import tempfile
import threading
import unittest
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
server = runpy.run_path(str(ROOT / "scripts/explorer/serve.py"))["server"]
info = runpy.run_path(str(ROOT / "bin/titan"))["info"]


class Explorer(unittest.TestCase):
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
        self.assertEqual(self.entry()["status"], "running")
        lock.unlink()
        (root / "failure.json").write_text("{}")
        self.assertEqual(self.entry()["status"], "failed")

    def test_perf_only_refresh_can_reuse_profiles(self):
        before = self.entry()
        (self.export / "perf.csv").write_text("step,wall_s\n1,1.0\n")
        after = self.entry()
        self.assertNotEqual(before["version"], after["version"])
        self.assertEqual(before["binary_version"], after["binary_version"])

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
