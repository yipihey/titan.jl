"""Exercise the sparse stage join without a local Julia installation."""
import csv
import math
from pathlib import Path
import shutil
import struct
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from pack_stream_frames import join_boundary, join_energy, join_lw, join_stage_replay, newton_pairs, rows, sha, write
from stream_series import collect, restart_steps

BASE = ROOT/"docs/verification/z19-ion-secant/characteristics/coupled/fluence"
TRIAL = BASE/"reference/leg"
SAVED = BASE.parent/"restart/through96"


def frames():
    return dict(scalars=["step"],frames=[dict(s=[k]) for k in range(73,84)])


class StageReplay(unittest.TestCase):
    def test_sparse_energy(self):
        import copy
        import json
        gamma = 2-math.sqrt(2)
        tr = gamma*(1+(1-gamma)**2/(gamma*(2-gamma)))
        step = dict(step="1",time="1",time_lo="0",dt="1",escaped_erg="2")
        audit = dict(step=step,checkpoint="state",power=dict(tr=[1.,-1.],bdf=[0.,0.]),
                     line=dict(step,angular="rays",tr_escape=2.,bdf_escape=2.,
                               tr_held=1.,bdf_held=1.,held_erg=1.,
                               energy_observer=sha((ROOT/"scripts/stream_energy_observer.jl").read_bytes())),
                     band=dict(step="1",signed_erg="3"),
                     closure=dict(step=1,adjusted_erg=5.,escaped_erg=2.,continuum_erg=3.,
                                  gas_erg=0.,refresh_erg=1.,remaining_erg=1.,tr_gas_erg=0.,bdf_gas_erg=0.))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"powers.json"
            def attach(data):
                meta = dict(fields=[["old","profile"]],scalars=["step","dt_s","imbalance","h2_escaped_erg"],
                            frames=[dict(s=[k,1.,5.,2.],n=2,off=8*k) for k in range(3)])
                path.write_text(json.dumps(data))
                raw,_,_ = join_energy(meta,struct.pack("<6f",*range(6)),[path],[step],
                                      [dict(angular="rays")],["state"])
                return meta,struct.unpack("<18f",raw)
            meta,binary = attach([audit])
            self.assertEqual(binary[::6],(0.,2.,4.))
            self.assertEqual([f["off"] for f in meta["frames"]],[0,24,48])
            self.assertTrue(all(map(math.isnan,binary[2:6]+binary[14:])))
            self.assertEqual(binary[8:12],struct.unpack("<4f",struct.pack("<4f",tr/2,-tr/2,0.,0.)))
            self.assertEqual(meta["frames"][1]["s"][-5:],[0.,0.,0.,1.,1.])
            for k in (0,2):
                self.assertEqual(meta["frames"][k]["s"][-5:],[None]*5)
            for data in ([],[audit,audit],[dict(audit,checkpoint="wrong")]):
                with self.assertRaises(ValueError):
                    attach(data)
            for source,key,value in (("line","angular","wrong"),("line","time_lo","1e-14"),
                                     ("line","tr_held",2.),("power","tr",[1.,2.]),
                                     ("closure","remaining_erg",0.),("band","signed_erg",0.)):
                bad = copy.deepcopy(audit)
                bad[source][key] = value
                with self.assertRaises(ValueError):
                    attach([bad])

    def test_ray_boundary(self):
        def meta():
            return dict(scalars=["step"],frames=[dict(s=[k]) for k in range(2)])
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            row=dict(step=1,time=4,time_lo=1e-17,dt=2,imbalance=-3,escaped_erg=7)
            write(root/"steps.csv",[row])
            energy=dict(row,tr_ray=1,tr_lab=5,bdf_ray=9,bdf_lab=2)
            table=root/"boundary.csv"
            write(table,[energy])
            index=meta()
            join_boundary(index,root,table)
            self.assertEqual(index["frames"][0]["s"],[0,None,None,None,None])
            self.assertEqual(index["frames"][1]["s"],[1,-3,3,0,7])
            for edit in (dict(time_lo=0),dict(step=2),dict(escaped_erg=-7),
                         dict(imbalance=3),dict(bdf_ray=math.nan),dict(dt=4)):
                table.unlink()
                write(table,[{**energy,**edit}])
                with self.assertRaises(ValueError):
                    join_boundary(meta(),root,table)

    def test_thin_lw_faces(self):
        def fixture(folder, **changes):
            meta = dict(fields=[["x","initial field"]],scalars=["step","time_s","time_lo_s"],
                        frames=[dict(n=3,off=12*k,s=[k,2*k,0]) for k in range(2)])
            index = dict(step=1,time=2,time_lo=0,nz=3,count=1,digest="abc")
            # Inward angular moment must use the right donor.
            c = 2.99792458e10
            row = dict(step=1,face=3,tau=.01,h=-.5,left=1,right=2,flux=c,bath=0,
                       target=-c,gap=2*c,area=4,relative=1)
            for key,value in changes.items():
                (index if key in index else row)[key] = value
            write(folder/"index.csv",[index])
            write(folder/"faces.csv",[row])
            binary,_ = join_lw(meta,bytes(24),["abc"],folder)
            return meta,struct.unpack("<30f",binary)

        with tempfile.TemporaryDirectory() as tmp:
            meta,values = fixture(Path(tmp))
            self.assertEqual(meta["frames"][1]["off"],60)
            self.assertEqual(meta["frames"][1]["s"][-4:],[1,1,8*2.99792458e10,.5])
            self.assertTrue(all(math.isnan(x) for x in values[3:15]))
            for i in range(18,30,3):
                self.assertTrue(math.isnan(values[i]) and math.isnan(values[i+2]))
            self.assertEqual(values[19],-values[22])
            self.assertLess(values[22],0)
        for key,bad in (("count",2),("digest","bad"),("time_lo",1),("face",4),
                        ("h",1.5),("tau",1),("relative",0),("left","nan"),("gap",0)):
            with self.subTest(key=key), tempfile.TemporaryDirectory() as tmp:
                with self.assertRaises(ValueError):
                    fixture(Path(tmp),**{key:bad})

    def test_failed_newton_replays(self):
        def joined(root):
            meta = dict(scalars=["step"],frames=[dict(s=[k]) for k in range(73,97)])
            _,note = join_stage_replay(meta,root,BASE/"retries",SAVED/"newton")
            self.assertIn("74–82, 86, 92",note)
            return meta

        with tempfile.TemporaryDirectory() as tmp:
            root = shutil.copytree(SAVED/"leg",Path(tmp)/"trial")
            for k in (86,92):
                shutil.copytree(SAVED/f"checkpoint-{k}",root/f"checkpoint-{k}")
            meta = joined(root)
            with self.assertRaisesRegex(ValueError,"Overlapping"):
                fresh = dict(scalars=["step"],frames=[dict(s=[k]) for k in range(73,97)])
                join_stage_replay(fresh,root,BASE/"retries",SAVED/"newton",SAVED/"newton")
            for frame in meta["frames"]:
                s = dict(zip(meta["scalars"],frame["s"],strict=True))
                k = s["step"]
                if k in (86,92):
                    gm = s["h2_midpoint_gmres"]+s["h2_endpoint_gmres"]
                    self.assertEqual(gm,592 if k==86 else 519)
                elif k>82:
                    self.assertEqual(frame["s"][1:],[None]*10)
            (root/"checkpoint-92/stream.h5").write_bytes(b"wrong")
            with self.assertRaisesRegex(ValueError,"checkpoint"):
                joined(root)

    def test_recorded_stages(self):
        # Build a direct-recording fixture from a verified retry replay.
        with tempfile.TemporaryDirectory() as tmp:
            root = shutil.copytree(SAVED/"leg",Path(tmp)/"trial")
            for k in (86,92):
                shutil.copytree(SAVED/f"checkpoint-{k}",root/f"checkpoint-{k}")
            steps = {int(r["step"]):r for r in rows(root/"steps.csv")}
            angular = {int(r["step"]):r["angular"] for r in rows(root/"restart.csv")}
            k,pair,_ = next(newton_pairs(SAVED/"newton", root, steps, angular))
            s = steps[k]
            remaining = int(s["gmres"])-sum(int(x["gmres"]) for x in pair)
            self.assertGreater(remaining,0)
            fields = dict(time=s["time"],time_lo=s["time_lo"],dt=s["dt"],angular=angular[k],
                          recorder=sha((ROOT/"scripts/cloud_stream_observe.jl").read_bytes()),
                          other_newton=0, other_gmres=remaining)
            source = [dict(x,**fields) for x in pair]
            def check(data, repeat=1):
                path = root/"direct.csv"
                path.unlink(missing_ok=True)
                write(path,data)
                meta = dict(scalars=["step"],frames=[dict(s=[i]) for i in range(73,97)])
                _,note = join_stage_replay(meta,root,BASE/"retries",recorded=[path]*repeat)
                self.assertIn(f"Recorded directly at {k}.",note)
                return dict(zip(meta["scalars"],meta["frames"][k-73]["s"],strict=True))
            frame = check(source)
            self.assertEqual(frame["h2_midpoint_gmres"]+frame["h2_endpoint_gmres"]+remaining,
                             int(s["gmres"]))
            with self.assertRaises(ValueError):
                check(source[:1])
            with self.assertRaises(ValueError):
                check(source,2)
            for field in ("step","stage","time_lo","angular","recorder","other_gmres",
                          "other_newton","gmres","newton","thermal"):
                with self.subTest(field=field), self.assertRaises(ValueError):
                    check([source[0],dict(source[1],**{field:"-1"})])

    def test_multiple_restarts(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            path = folder/"resumed_at"
            self.assertEqual(restart_steps(folder,120),[])
            path.write_text("40\n110\n")
            self.assertEqual(restart_steps(folder,120),[40,110])
            for invalid in ("","110 40","40 40","0","120"):
                path.write_text(invalid)
                with self.assertRaises(ValueError):
                    restart_steps(folder,120)

    def test_mixed_history_join(self):
        source = SAVED.parent/"transition/mixed/leg"
        with tempfile.TemporaryDirectory() as tmp:
            first,leg,out = (Path(tmp)/key for key in ("first","leg","out"))
            first.mkdir()
            leg.mkdir()
            for step in range(231,235):
                target = first if step<=232 else leg
                shutil.copy(source/f"step-{step}.h5",target)
                shutil.copytree(source/f"checkpoint-{step}",target/f"checkpoint-{step}")
            for name in ("steps.csv","restart.csv","cost.csv","writes.csv","work.csv"):
                lines=(source/name).read_bytes().splitlines(keepends=True)
                (first/name).write_bytes(b"".join(lines[:3]))
                (leg/name).write_bytes(lines[0]+b"".join(lines[3:]))
            parent=source/"checkpoint-232"
            collect(first,leg,parent,234,out)
            self.assertEqual(restart_steps(out,234),[232])
            for file in source.rglob("*"):
                if file.is_file():
                    self.assertEqual((out/file.relative_to(source)).read_bytes(),file.read_bytes())
            # Reusing a step number from another run must not pass.
            invalid=Path(tmp)/"invalid"
            shutil.copytree(source/"checkpoint-231",invalid/"checkpoint-232")
            with self.assertRaisesRegex(ValueError,"Wrong restart"):
                collect(first,leg,invalid/"checkpoint-232",234,invalid/"out")
            (leg/"work.csv").write_text((leg/"work.csv").read_text().replace("233,","235,"))
            with self.assertRaisesRegex(ValueError,"Missing step 233"):
                collect(first,leg,parent,234,invalid/"out")
            self.assertFalse((invalid/"out").exists())

    def test_sparse(self):
        meta = frames()
        join_stage_replay(meta,TRIAL,BASE/"retries")
        expected = rows(BASE/"retries/fixed/check/work.csv")
        for edge in (0,-1):
            self.assertEqual(meta["frames"][edge]["s"][1:],[None]*10)
        for frame,r in zip(meta["frames"][1:-1],expected,strict=True):
            s = dict(zip(meta["scalars"],frame["s"],strict=True))
            self.assertEqual(s["step"],int(r["step"]))
            for key,field in (("newton","newton"),("gmres","accepted_gmres")):
                self.assertEqual(s["h2_midpoint_"+key]+s["h2_endpoint_"+key],int(r[field]))

    def test_reject_inconsistent(self):
        tests = [("audit/comparison","same_state","false"),("fixed/restart","angular","unknown"),
                 ("fixed/steps","time_lo","0"),("fixed/lines","stage","endpoint"),
                 ("fixed/lines","newton","100"),("fixed/lines","gmres","-1")]
        for file,key,bad in tests:
            with self.subTest(key=key), tempfile.TemporaryDirectory() as tmp:
                path = shutil.copytree(BASE/"retries",Path(tmp)/"trace")
                name = path/(file+".csv")
                data = rows(name)
                data[0][key] = bad
                with name.open("w",newline="") as stream:
                    writer = csv.DictWriter(stream,fieldnames=data[0])
                    writer.writeheader()
                    writer.writerows(data)
                with self.assertRaises(ValueError):
                    join_stage_replay(frames(),TRIAL,path)


if __name__=="__main__":
    unittest.main()
