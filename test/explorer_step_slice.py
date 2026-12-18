"""Exercise the explorer on a verified slice without exposing any live files."""
from contextlib import contextmanager
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import threading

from cloud_prefix import pinned_provenance, recorded_span
from explorer.serve import server


@contextmanager
def serve_slice(source):
    pin = source/"pin"
    first, last = recorded_span(pin,1)
    pinned_provenance(source,pin/"prefix.sha256",range(first,last+1))
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        shutil.copytree(source/"export",root/"export")
        for name in ("config.toml","boundary.toml","provenance.json"):
            shutil.copyfile(source/name,root/name)
        for name in ("solver.csv","conservation.csv","h2_stages.csv","radiation_budget.csv"):
            shutil.copyfile(pin/name,root/name)
        # Only the input digests are needed for the geometry query.
        with (root/"latest.toml").open("x") as file:
            for name in ("config","boundary"):
                digest = hashlib.sha256((root/f"{name}.toml").read_bytes()).hexdigest()
                print(f'{name} = "{digest}"',file=file)
        with server([root],0,lambda _:{"state":"saved"},first_run=1) as http:
            thread = threading.Thread(target=http.serve_forever,args=(0.05,))
            thread.start()
            try:
                base = f"http://127.0.0.1:{http.server_port}/?run=run1"
                yield root,base,first,last
            finally:
                http.shutdown()
                thread.join()


def replay(source):
    with serve_slice(source) as (root,base,first,_):
        url = f"{base}&view=steps&step={first+1}"
        subprocess.run(["node",Path(__file__).with_name("explorer_steps.cjs"),url,root],check=True)
        subprocess.run(["node",Path(__file__).with_name("explorer_continuum.cjs"),base,
                        root/"radiation_budget.csv"],check=True)


if __name__=="__main__":
    replay(Path(sys.argv[1]))
