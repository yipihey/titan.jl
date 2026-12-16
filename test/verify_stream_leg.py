"""Verify a completed Run 66 leg and rebuild the explorer from its restart history.

WORK holds the complete prior throughN/ series and the new legM/.
The archive supplies the early independent replays and each prior leg's
validated energy and stage records. Only read finished, local runs.
"""
import argparse
import csv
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import sys

from archive_stream_leg import ROOT, archive
from stream_series import collect, restart_steps


COUPLED = ROOT/"docs/verification/z19-ion-secant/characteristics/coupled"
PYTHON = (sys.executable,"-B")


def run(*cmd):
    script = next(v for v in map(str,cmd)
                  if not v.startswith("-") and v.endswith((".jl",".py",".cjs")))
    print("Running",script,flush=True)
    subprocess.run(cmd,cwd=ROOT,check=True)


def same_prefix(prior,current):
    if not prior.stat().st_size:
        raise ValueError(f"Empty reference {prior}")
    with current.open("rb") as f:
        if f.read(prior.stat().st_size)!=prior.read_bytes():
            raise ValueError(f"Revised earlier results in {current}")


class Leg:
    def __init__(self,work,stop,history):
        self.work, self.stop, self.history = work, stop, history
        self.leg = work/f"leg{stop}"
        self.series = work/f"through{stop}"
        with (self.leg/"steps.csv").open() as f:
            steps = [int(r["step"]) for r in csv.DictReader(f)]
        if not steps or steps != list(range(steps[0],stop+1)):
            raise ValueError("Expected a complete consecutive leg")
        self.parent = steps[0]-1
        self.previous = history/f"through{self.parent}"
        self.frames = work/f"frames{stop}"
        self.lw = work/f"lw{stop}"
        self.boundary = work/f"boundary{stop}.csv"
        self.energy = work/f"verified{stop}.json"
        self.cont = work/f"cont{stop}"
        self.summary = work/f"summary{stop}.csv"
        self.view = work/f"view{stop}"
        self.coherence = work/f"coherence{stop}.csv"

    def evidence(self):
        # Measured stages start at the replay of 140, direct row budgets
        # at 151. Earlier stages are independently reconstructed replays.
        history = self.history
        restarts = restart_steps(self.series,self.stop)
        if not restarts or restarts[-1]!=self.parent or not {140,150}<=set(restarts):
            raise ValueError("Unexpected Run 66 restart history")
        retry = history.parent/"fluence/retries"
        traces = [history/f"through{k}"/name for k,name in
                  ((96,"newton"),(120,"newton"),(130,"lw/solver/trace"),
                   (130,"growth/trace"),(140,"newton"))]
        stages = [history/"through150/leg/parent-stages.csv"]
        power = []
        for k in restarts:
            if k>=150:
                stages.append(history/f"through{k}/leg/stages.csv")
            if k>150:
                power.append(history/f"through{k}/energy/verified.json")
        stages.append(self.leg/"stages.csv")
        power.append(self.energy)
        return retry,traces,stages,[f"--energy={p}" for p in power]

    def pack(self,dest):
        retry,traces,stages,power = self.evidence()
        extra = [f"--coherence={self.coherence}"] if self.coherence.is_file() else []
        run(*PYTHON,"scripts/pack_stream_frames.py",f"--boundary={self.boundary}",*extra,
            *power,f"--lw={self.lw}",*(f"--recorded={s}" for s in stages),
            self.series,self.frames,dest,retry,*traces)

    def browser(self,url):
        retry,traces,stages,power = self.evidence()
        saved = self.history/f"through{self.stop}"
        extra = [f"--coherence={self.coherence}"] if self.coherence.is_file() else []
        run("node","test/explorer_ir_stream.cjs",url,self.frames/"checked.csv",
            retry/"fixed/check/work.csv",*(p/"stages.csv" for p in traces),*stages,
            f"--boundary={self.boundary}",f"--centre={self.cont}/history.csv",*power,
            f"--rates={self.summary}",f"--chemistry={saved}/chemistry/integrated.csv",
            f"--lw-step={saved}/lw/lw-step.csv",*extra)

    def verify(self,project,tables,root,pin,schedule):
        w,k,parent = self.work,self.stop,self.parent
        previous = w/f"through{parent}"
        bundle = previous/f"checkpoint-{parent}"
        inputs = tables,root,pin,schedule
        j = ("julia","--startup-file=no","--compiled-modules=existing","-O2","-t1",f"--project={project}")
        old = (self.previous/"leg/stages.csv").read_bytes().splitlines()
        if [old[0],*old[-2:]] != (self.leg/"parent-stages.csv").read_bytes().splitlines():
            raise ValueError("Last two stages changed on restart")
        collect(previous,self.leg,bundle,k,self.series)
        run(*j,"test/check_stream_history.jl",root,pin,schedule,w/f"bundles{k}.csv",
            self.leg/f"checkpoint-{parent+1}",self.leg/f"checkpoint-{k}")
        run(*j,"scripts/cloud_stream_frames.jl",*inputs,self.series,self.frames,str(k))
        same_prefix(self.previous/"checked.csv",self.frames/"checked.csv")
        cloud = w/f"series{k}.h5"
        run(*j,"scripts/pack_ir_coupled.jl","pack",self.series,cloud,"ray",pin,str(k))
        run(*j,"scripts/stream_lw.jl",*inputs,self.series,self.lw)
        run(*j,"scripts/pack_ir_coupled.jl","boundary",cloud,self.boundary)
        same_prefix(self.previous/"boundary.csv",self.boundary)
        run(*PYTHON,"test/check_stream_closure.py",self.series,self.leg,
            w/f"closure{k}.csv",f"--export={self.energy}")
        run(*PYTHON,"test/check_ir_coherence.py",self.series,self.coherence)
        self.pack(self.view)
        run(*PYTHON,"test/check_stream_frames.py",self.series,self.view,self.lw,self.summary)
        faces = w/f"faces{k}.csv.gz"
        with (self.lw/"faces.csv").open("rb") as src, faces.open("xb") as raw:
            with gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0) as dst:
                shutil.copyfileobj(src,dst)
        run(*PYTHON,"test/check_stream_continuation.py",self.series,self.frames/"checked.csv",
            faces,self.cont,self.lw/"coverage.csv")
        same_prefix(self.previous/"lw/history.csv",self.cont/"history.csv")
        same_prefix(self.previous/"lw/summary.csv",self.summary)
        archive(w,k,self.history/f"through{k}",ROOT)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("stop",type=int)
    parser.add_argument("--history",type=Path,default=COUPLED/"restart")
    commands = parser.add_subparsers(dest="command",required=True)
    verify = commands.add_parser("verify",help="Reconstruct, check and archive a fresh completed leg")
    for name in ("project","tables","root","pin","schedule"):
        verify.add_argument(name,type=Path)
    commands.add_parser("pack",help="Rebuild a verified view").add_argument("dest",type=Path)
    commands.add_parser("browser",help="Check local desktop and phone exports").add_argument("url")
    args = parser.parse_args()
    leg = Leg(args.work.resolve(strict=True),args.stop,args.history.resolve(strict=True))
    os.environ["PYTHONPATH"] = os.pathsep.join(str(ROOT/p) for p in ("test","scripts"))
    for key in ("JULIA_NUM_THREADS","JULIA_NUM_GC_THREADS","JULIA_IMAGE_THREADS","JULIA_CPU_THREADS",
                "JULIA_NUM_PRECOMPILE_TASKS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS"):
        os.environ[key] = "1"
    if args.command=="verify":
        leg.verify(*(p.resolve(strict=True) for p in
                     (args.project,args.tables,args.root,args.pin,args.schedule)))
    elif args.command=="pack":
        leg.pack(args.dest.resolve())
    else:
        leg.browser(args.url)


if __name__=="__main__":
    main()
