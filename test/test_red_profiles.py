"""Check the recorded 20,000 solar mass red startup sensitivities."""
import csv
import json
import tempfile
from unittest.mock import patch
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from types import SimpleNamespace
from cloud_prefix import continuation_step, file_digest
from red_reversal import blue_motion, common_clocks, timeline, wave, M_SUN, inner_three, matched, check_sampling
from cloud_heat import L_SUN
from red_stress import gradient
from red_wave_speed import crest, speeds

ROOT = Path(__file__).resolve().parents[1] / "docs/verification/red"


def rows(name):
    with (ROOT/name).open() as f:
        return [{k: float(v) if v else None for k,v in row.items()} for row in csv.DictReader(f)]


class RedInitial(unittest.TestCase):
    def test_shell_two_vs_both_neighbours(self):
        snap = SimpleNamespace(time=1.,mass=[1.,1.,1.],
            config={"convection":{"enabled":True},"radiation":{"ngroups":1}},
            state=dict(r=[0.,1.,2.,3.],T=[251.,250.,253.],rho=[1.]*3,
                       E_1=[6.,4.,3.],w=[0.,0.,1.,0.]),
            frame=dict(L_conv=[0.,2/L_SUN,2/L_SUN],cv_heat=[0.,-4.,4.]))
        row = inner_three(snap)
        self.assertEqual(row["third_minus_second_K"],3.)
        self.assertEqual(row["ir_first_minus_second_rel"],0.5)
        self.assertEqual(row["ir_third_minus_second_rel"],-0.25)
        self.assertAlmostEqual(row["conv_23_erg_s"],4.)
        self.assertEqual(row["conv_23_sign_resolved"],1)
        snap.frame.update(L_conv=[0.]*3,cv_heat=[0.]*3)
        self.assertEqual(inner_three(snap)["conv_23_sign_resolved"],0)
        snap.state["E_1"][1] = 0.
        with self.assertRaisesRegex(ValueError,"IR density"):
            inner_three(snap)

    def test_continuation_identity(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            child = base/"child"
            ck = "ck_000000027.h5"
            for d in (base,child,child/"parent"):
                (d/"ck").mkdir(parents=True)
                (d/"ck"/ck).write_bytes(b"state")
                for f in ("config.toml","boundary.toml","changes.patch","Manifest.toml"):
                    (d/f).write_bytes(b"same")
            parent = dict(git="solver",files={"input":"hash"})
            (base/"provenance.json").write_text(json.dumps(parent))
            meta = dict(**parent,args=["branch"],parent_provenance_sha256=file_digest(base/"provenance.json"),
                        parent=dict(step=27,file=ck,sha256=file_digest(base/"ck"/ck)))
            (child/"provenance.json").write_text(json.dumps(meta))
            with patch("cloud_prefix.subprocess.run") as diff:
                diff.return_value.returncode = 0
                self.assertEqual(continuation_step(base,child),27)
                diff.assert_called_once_with(["h5diff","-q",base/"ck"/ck,child/"ck"/ck])
                diff.return_value.returncode = 1
                with self.assertRaisesRegex(ValueError,"differs"):
                    continuation_step(base,child)
                diff.return_value.returncode = 0
                for name in ("config.toml","parent/ck/"+ck):
                    path = child/name
                    saved = path.read_bytes()
                    path.write_bytes(b"changed")
                    with self.assertRaises(ValueError):
                        continuation_step(base,child)
                    path.write_bytes(saved)
                (base/"provenance.json").write_text(json.dumps(dict(parent,git="different")))
                with self.assertRaisesRegex(ValueError,"parent or solver"):
                    continuation_step(base,child)

    def test_inward_pattern(self):
        snap = SimpleNamespace(state={"r":[0.,1.,2.,3.],"u":[0.,2.,1.,-1.],
                                      "rho":[1.]*3,"T":[1.]*3},
                               frame={"cv_mach":[.25,.375,0.],"u":[1e-5,1.5e-5,0.],
                                      "logT":[0.]*3,"logrho":[0.]*3})
        start = dict(step=1,time_s=0.,time_lo_s=0.,**crest(snap))
        self.assertEqual(start["inward_cm_s"],-2.75)
        end = dict(start,step=2,time_s=2.,r_cm=.5,inner_cm=.25,outer_cm=.75,inward_cm_s=-2.)
        row, = speeds([start,end])
        self.assertEqual(row["pattern_cm_s"],-.25)
        self.assertEqual(row["acoustic_cm_s"],-2.375)
        self.assertEqual(row["low_cm_s"],-.625)
        self.assertEqual(row["high_cm_s"],.125)
        with self.assertRaises(ValueError):
            list(speeds([start,dict(end,step=3)]))
        snap.state["u"] = [0.,-1.,-2.,-3.]
        self.assertIsNone(crest(snap))
        snap.state["u"] = [0.,1.,1.,-1.]
        with self.assertRaises(ValueError):
            crest(snap)

    def test_resolved_red_wave_samples(self):
        folder = "density/space/wave/"
        for name,step in (("base",33),("fine",36)):
            final = rows(folder+name+".csv")[-1]
            speed = rows(folder+name+"-speed.csv")[-1]
            self.assertEqual(final["step"],step)
            self.assertEqual(final["time_s"],speed["time_s"])
            self.assertEqual(speed["time_lo_s"],0)
            self.assertEqual(final["max_u_km_s"],speed["peak_cm_s"]/1e5)
            self.assertLess(speed["low_cm_s"],speed["acoustic_cm_s"])
            self.assertLess(speed["acoustic_cm_s"],speed["high_cm_s"])
            self.assertLess(speed["high_cm_s"],0)
            self.assertGreater(speed["peak_cm_s"],0)
        edge = next(r for r in rows(folder+"force.csv") if r["shell"]==130)
        self.assertGreater(edge["pressure"],0)
        self.assertLess(edge["trial_pressure"],0)

    def test_radiative_gradient(self):
        data = dict(ambient_inner=2.,ambient_outer=2.,gas_inner=1.,gas_outer=0.5,
                    gamma=1.5,dlnrho=0.1)
        self.assertEqual(gradient(data)["drive"],0.1)
        data["ambient_outer"] = 1.5
        self.assertEqual(gradient(data)["radiation_term"],0.)
        data["gamma"] = 0
        with self.assertRaisesRegex(ValueError,"positive"):
            gradient(data)

    def test_red_energy_replay(self):
        def table(name):
            return rows("density/settling/"+name+".csv")
        hist,stress,power = map(table,("history","stress","power"))
        faces,energy = table("faces"),table("energy")
        self.assertEqual((len(hist),len(stress),len(power),len(faces),len(energy)),
                         (77,76,76,456,532))
        for j,(h,s,p) in enumerate(zip(hist[1:],stress,power,strict=True)):
            face = faces[6*j+1]
            inner,outer = energy[7*j+1:7*j+3]
            for r in (h,s,p,face,inner,outer):
                self.assertEqual(r["step"],j+1)
                self.assertEqual(r["time_s"],h["time_s"])
            self.assertEqual(h["time_lo_s"],s["time_lo_s"])
            self.assertEqual(s["delta_T_K"],outer["T_K"]-inner["T_K"])
            self.assertEqual(s["F_conv"],p["replay_flux"])
            self.assertEqual(s["F_conv"],face["flux"])
            for k,v in gradient(face).items():
                self.assertEqual(v,s[k])
            # Independently check the outer-minus-inner logarithmic difference.
            d = face["dlnrho"]-math.log(face["ambient_outer"]/face["ambient_inner"])/face["gamma"]
            self.assertAlmostEqual(d,s["drive"],delta=2*math.ulp(1.))
            self.assertLess(s["ir_tau_pair"],s["tie_lo"])
        self.assertLess(s["gas_only"],0.)
        self.assertGreater(s["drive"],0.)
        self.assertGreater(s["delta_T_K"],0.)
        self.assertLess(inner["conv"],0.)
        self.assertGreater(outer["conv"],0.)
        self.assertLess(outer["line"],inner["line"])
        self.assertGreater(outer["total"],inner["total"])
        self.assertEqual(max(r["outward_faces"] for r in hist[56:]),0.)
        self.assertEqual(max(r["peak_positive_fraction"] for r in hist),hist[0]["peak_positive_fraction"])

    def test_initial_outflow_is_not_a_velocity_change(self):
        initial = dict(r=[0.,1.,2.,3.],u=[0.,10.,20.,-5.])
        snap = SimpleNamespace(initial=initial,mass=[4.,8.,16.],
            state=dict(**initial,T=[2.]*3,x_chem_2=[0.01]*3),
            frame=dict(mom_gravity=[-4.,-4.],mom_pressure=[3.,3.],mom_net=[-1.,-1.],
                       mom_radiation=[0.,0.],mom_viscosity=[0.,0.],mom_advection=[0.,0.]))
        start = blue_motion(snap,2)
        self.assertEqual(start["core_du_erg"],0.)
        self.assertIsNone(start["peak_change_face"])
        snap.state["u"] = [0.,11.,18.,500.]
        row = blue_motion(snap,2)
        self.assertEqual((row["peak_change_face"],row["peak_du_cm_s"]),(2,-2.))
        self.assertEqual(row["core_du_erg"],11.)
        self.assertEqual(row["core_pressure_over_gravity"],.75)
        self.assertEqual(row["core_net_over_gravity"],-.25)
        self.assertEqual(row["core_abs_net_over_gravity"],.25)
        snap.state["u"] = [1.,10.,20.,-5.]
        with self.assertRaisesRegex(ValueError,"origin"):
            blue_motion(snap,2)
        report = blue_motion(snap,2,report_origin=True)
        self.assertEqual(report["origin_u_cm_s"],1.)
        self.assertEqual(report["first_face_u_cm_s"],10.)
        self.assertEqual(report["core_du_erg"],1.)
        for bad in (float("nan"),float("inf")):
            snap.state["u"][0] = bad
            with self.assertRaisesRegex(ValueError,"origin"):
                blue_motion(snap,2,report_origin=True)
        snap.state["u"][0] = 0.
        snap.state["r"][0] = 0.1
        with self.assertRaisesRegex(ValueError,"origin"):
            blue_motion(snap,2,report_origin=True)

    def test_plateau_wave(self):
        # The first two shells have the same sign but very different mass.
        # Shell three is at rest and shell four lies outside the plateau.
        snap = SimpleNamespace(mass=[M_SUN*x for x in (1,8,7,20)],
                               state={"u":[0.,2e5,2e5,-2e5,4e5]},
                               frame={"cv_mach":[0.5,1.,0.,2.]})
        stats = wave(snap,3)
        self.assertAlmostEqual(stats["plateau_out_msun"],9.)
        self.assertAlmostEqual(stats["exterior_out_msun"],20.)
        self.assertAlmostEqual(stats["plateau_out_rms_km_s"],math.sqrt(33/16))
        self.assertEqual(stats["plateau_out_max_mach"],1.)
        self.assertEqual(stats["edge_u_km_s"],-2.)
        snap.state["u"] = [0.,-1.,-1.,-1.,-1.]
        self.assertEqual(wave(snap,3)["plateau_out_max_mach"],0.)
        snap.frame["cv_mach"][0] = math.nan
        with self.assertRaisesRegex(ValueError,"Mach"):
            wave(snap,3)

    def test_match_includes_low_clock_and_unshared_increments(self):
        def ledger(steps):
            times = "step,time_s,time_lo_s\n"
            powers = "step,h2_escaped_erg,imbalance\n"
            for k,(lo,energy) in enumerate(steps,1):
                times += f"{k},1e17,{lo}\n"
                powers += f"{k},{energy},{-energy}\n"
            return timeline({"solver.csv":times.encode(),"conservation.csv":powers.encode()})
        a = ledger([(0,1),(1,2),(2,3)])
        b = ledger([(0,1),(2,5)])
        self.assertEqual(common_clocks(a,b),[(0.,0.),(1e17,0.),(1e17,2.)])
        self.assertEqual(a[1e17,2.],(3,6.,-6.))
        self.assertEqual(b[1e17,2.],(2,6.,-6.))
        with self.assertRaisesRegex(ValueError,"complete clock"):
            common_clocks(a,ledger([(0,1),(1,5)]))

    def test_subset_keeps_other_panels_and_plateau(self):
        with tempfile.TemporaryDirectory() as tmp:
            roots = [Path(tmp)/k for k in ("original","trial")]
            paths = [root/"fig.csv" for root in roots]
            base = ["n_r,1,3","n_r,2,3","n_r,3,2","n_r,4,2","n_r,5,1"]
            def write(i,points,speed=-1,code="same"):
                roots[i].mkdir(exist_ok=True)
                files = {"data/abn02_red_fig2.csv":str(i),"src/Titan.jl":code}
                (roots[i]/"provenance.json").write_text(json.dumps({"files":files}))
                paths[i].write_text("\n".join(["curve,x,y",*points,f"vr_M,2,{speed}"]))
            write(0,base)
            keep = [base[0],base[1],base[-1]]
            write(1,keep)
            check_sampling(roots,paths)
            for points in (base,base[1:],base[:-1],keep+["n_r,3,2.1"],keep+[keep[-1]]):
                write(1,points)
                with self.assertRaisesRegex(ValueError,"subset"):
                    check_sampling(roots,paths)
            for kw in (dict(speed=-2),dict(code="changed")):
                write(1,keep,**kw)
                with self.assertRaisesRegex(ValueError,"outside panel A"):
                    check_sampling(roots,paths)

    def test_solver_pair_requires_identical_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            a,b = Path(tmp)/"control", Path(tmp)/"trial"
            for root in (a,b):
                root.mkdir()
                (root/"provenance.json").write_text(json.dumps({"args":["--red-density"],"git":root.name}))
                (root/"Manifest.toml").write_text("version = 1")
                (root/"boundary.toml").write_text("rho_outer = 2")
            source = a/"provenance.json"
            def start():
                return SimpleNamespace(config={},state={"r":[0,1],"u":[0,-1]},time=0.,time_lo=0.)
            left,right = start(),start()
            ledger = {"solver.csv":b"step,time_s,time_lo_s\n",
                      "conservation.csv":b"step,h2_escaped_erg,imbalance\n"}
            def compare():
                with patch("red_reversal.source_profile",return_value=source), \
                     patch("red_reversal.samples",return_value=[(0,0),(0,0)]), \
                     patch("red_reversal.collect",return_value=ledger), \
                     patch("red_reversal.snapshot",side_effect=[left,right]), \
                     patch("red_reversal.measure",return_value={}), \
                     patch("red_reversal.cooling_peak",return_value={}):
                    return [r["profile"] for r in matched(a,0,b,0,vary="solver")]
            self.assertEqual(compare(),["control","trial"])
            right.state["u"][1] = 0.
            with self.assertRaisesRegex(ValueError,"initial states"):
                compare()
            right = start()
            right.config["changed"] = True
            with self.assertRaisesRegex(ValueError,"configuration"):
                compare()
            (b/"Manifest.toml").write_text("version = 2")
            with self.assertRaisesRegex(ValueError,"dependencies"):
                compare()
            (b/"boundary.toml").write_text("rho_outer = 1")
            with self.assertRaisesRegex(ValueError,"boundary"):
                compare()

    def test_timestep_pairs(self):
        data = ROOT/"density/time"
        with (data/"paired.csv").open() as f:
            pairs = list(csv.DictReader(f))
        self.assertEqual(len(pairs),48)
        for name in ("baseline","refined"):
            with (data/(name+"-wave.csv")).open() as f:
                wave_rows = list(csv.DictReader(f))
            with ((data/"fit" if name=="refined" else data.parent/"matched/fit")/"solver.csv").open() as f:
                solver = list(csv.DictReader(f))
            for row in pairs:
                if row["profile"]!=name:
                    continue
                i = int(row["step"])
                for k in row.keys() & wave_rows[i].keys():
                    self.assertEqual(row[k],wave_rows[i][k])
                if i:
                    self.assertEqual(float(row["time_lo_s"]),float(solver[i-1]["time_lo_s"]))
            self.assertEqual(int(pairs[-1 if name=="refined" else -2]["step"]),len(solver))
        for i,(a,b) in enumerate(zip(pairs[::2],pairs[1::2],strict=True)):
            self.assertEqual((a["profile"],b["profile"]),("baseline","refined"))
            for key in ("time_s","time_lo_s"):
                self.assertEqual(a[key],b[key])
            # The first 22 accepted intervals have identical durations.
            if i<=22:
                self.assertEqual({k:v for k,v in a.items() if k!="profile"},
                                 {k:v for k,v in b.items() if k!="profile"})

    def test_integrated_density(self):
        knots = rows("density/knots.csv")
        forces = rows("density/forces.csv")
        self.assertEqual(len(knots),42)
        for row in knots:
            residual = row["integral_msun"]/row["panel_b_msun"]-1
            self.assertEqual(residual,row["relative_error"])
        self.assertEqual(len(forces),200)
        for base,trial in zip(rows("forces.csv"),forces,strict=True):
            self.assertEqual(base["r_pc"],trial["r_pc"])
            self.assertEqual(base["dm_msun"],trial["dm_msun"])
            self.assertLess(trial["u_cm_s"],0)
        self.assertAlmostEqual(forces[-1]["gas_msun"],20000)
        self.assertGreater(forces[131]["support"],0)
        with (ROOT/"density/refinement.csv").open() as f:
            table = list(csv.DictReader(f))
        self.assertEqual(len(table),8)
        for original,trial in zip(table[::2],table[1::2],strict=True):
            self.assertEqual(original["zones"],trial["zones"])
            self.assertEqual(trial["profile"],"density")
            self.assertAlmostEqual(float(trial["total_msun"]),float(original["total_msun"]))
            self.assertLess(abs(float(trial["min_pressure_over_g"])),abs(float(original["min_pressure_over_g"])))

    def test_matched_initial_impulse(self):
        base,fit = [rows("density/"+name+"-impulse.csv") for name in ("control","fit")]
        for a,b in zip(base,fit,strict=True):
            for key in ("radius_cm","start_s","end_s","shell"):
                self.assertEqual(a[key],b[key])
            for r in (a,b):
                self.assertEqual(r["du_cm_s"],r["u_cm_s"]-r["u0_cm_s"])
                self.assertAlmostEqual(r["du_cm_s"]-r["mass_term"]-r["net"],r["residual_cm_s"])
        self.assertEqual(base[0]["u0_cm_s"],fit[0]["u0_cm_s"])
        self.assertLess(fit[0]["du_cm_s"],base[0]["du_cm_s"])
        self.assertLess(base[-1]["pressure"],0)
        self.assertGreater(fit[-1]["pressure"],0)

    def test_initial_reversal_precedes_central_rebound(self):
        track = rows("density/control/reversal.csv")
        flow = rows("density/centre.csv")
        self.assertEqual(len(track),41)
        for row,face in zip(track[1:],flow,strict=True):
            self.assertEqual(row["time_s"],face["time_s"])
            self.assertEqual(row["centre_K"],face["T1_K"])
            self.assertEqual(row["centre_minus_next_K"],face["T1_K"]-face["T2_K"])
        first = next(row for row in track if row["outward_faces"])
        self.assertEqual(first["face"],130)
        self.assertLess(first["time_s"],min(track,key=lambda r:r["centre_K"])["time_s"])
        self.assertGreater(track[-1]["centre_K"],track[0]["centre_K"])

    def test_offline_mass_and_pressure(self):
        p, density, forces = map(rows, ("pressure.csv","panel.csv","forces.csv"))
        self.assertEqual(len(p),200)
        self.assertEqual(len(density),len(p))
        self.assertEqual(len(forces),len(p))
        total=math.fsum(r["dm_msun"] for r in p)
        ratio=total/density[-1]["panel_a_enclosed_solar"]
        self.assertAlmostEqual(total,20000)
        for i,(row,d,face) in enumerate(zip(p,density,forces),1):
            self.assertEqual(row["shell"],i)
            self.assertEqual(face["face"],i)
            self.assertEqual(d["shell"],i)
            self.assertEqual(row["rho"],d["initial_rho"])
            self.assertLess(face["u_cm_s"],0)
            self.assertAlmostEqual(row["rho_normalized"]/d["panel_a_rho"],ratio)
        # Roundoff allowance for volumes, densities, and the original
        # pressure projection's 32-epsilon stopping rule.
        for name,pressure in (("fit_rho","p_fit"),("rho_normalized","p_normalized")):
            mass=math.fsum(r["dm_msun"]*r[name]/r["rho"] for r in p)
            self.assertLessEqual(abs(mass-total),32*math.ulp(total))
            for a,b in zip(p,p[1:]):
                self.assertLessEqual(b[pressure]-a[pressure],32*math.ulp(a[pressure]))
        self.assertGreater(max(b["p"]/a["p"] for a,b in zip(p,p[1:])),1.24)
        self.assertGreater(max(b["fit_rho"]/a["fit_rho"] for a,b in zip(p,p[1:])),1.005)
        self.assertLess(forces[131]["support"],-44)
        self.assertLess(density[132]["panel_a_over_previous"],1)


if __name__=="__main__":
    unittest.main()
