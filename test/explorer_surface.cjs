// node test/explorer_surface.cjs RUN_URL surface.csv [rounding-check.csv]
const assert = require("node:assert/strict");
const path = require("node:path");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,reference,rounding] = process.argv.slice(2);
(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    const target = new URL(url);
    target.searchParams.set("view","surface");
    await page.goto(target.href);
    await page.waitForFunction(()=>window.__ready);
    const synthetic = await page.evaluate(()=>{
      const sample = (j,g=-1,p=1) => {
        const f = {mom_gravity:[-1,g,-1],mom_pressure:[1,p,100],mom_radiation:[1,1,1]};
        const s = {j_hydrostatic:j};
        coreBalance(f,s);
        return [s.core_imbalance,s.core_imbalance_face,s.core_static_at_peak,s.core_viscosity_at_peak];
      };
      return [sample(1),sample(2),sample(3),sample(3,0),sample(3,-1,NaN),sample(4)];
    });
    const gap = [NaN,NaN,NaN,NaN];
    assert.deepEqual(synthetic,[gap,[1,1,1,NaN],[1,1,1,NaN],gap,gap,gap]);
    const prior = await page.evaluate(()=>{
      const sample = (step=2,outer=3,core=3,prior=2) => {
        const f = {mom_gravity:[-1,-1,-1],mom_pressure:[2,4,100],
          mom_radiation:[0,0,0],logr_o:[1,2,outer]};
        const s = {step,j_hydrostatic:core};
        coreBalance(f,s,{n:3,s:{step:1,j_hydrostatic:prior},f:{logr_o:[1,2,3]}});
        return s.core_previous_extent;
      };
      return [sample(),sample(3),sample(2,4),sample(2,3,1),sample(2,3,2,3),sample(2,3,2,1)];
    });
    assert.deepEqual(prior,[1,NaN,NaN,1,3,NaN]);
    assert.equal(await page.inputValue("#ty"),"has_protostar");
    assert.deepEqual(await page.evaluate(()=>[
      centralCriterion(-4,0), centralCriterion(-3,0.8), centralCriterion(-3.5,.25),
      centralCriterion(-3,0), centralCriterion(-4,.3), centralCriterion(-2.5,NaN),
      centralCriterion(-3.5,NaN)
    ]),[NaN,NaN,NaN,1,0,1,NaN]);
    assert.equal(await page.inputValue("#tx"),"step");
    const rows = read(reference);
    const first = rows.find(r=>r.edge>0);
    assert(first.M_hydrostatic>0 && first.M_hydrostatic<0.0005);
    assert.equal(await page.evaluate(()=>RUNS[ST.run].frames[ST.i].s.step),first.step);
    assert((await page.textContent("#chips")).includes(first.M_hydrostatic.toExponential(2)+" M☉"));
    for (const [key,pattern] of [["has_protostar",/six-face search/],
        ["central_criterion",/ambiguous Float32/],
        ["M_hydrostatic",/hydrostatic balance/],["M_surface",/change of face/],
        ["core_imbalance",/Float32/],["core_imbalance_face",/innermost face/],
        ["core_previous_extent",/previous step/],
        ["centre_h2_net_fraction",/reverse the sign/],["centre_dt_over_chem",/tracer balance/],
        ["core_static_at_peak",/selected face/],["core_viscosity_at_peak",/Artificial viscosity/],
        ["R_accretion_shock",/finer grids/],["Mdot_surface",/two faces outside/]]) {
      await page.selectOption("#ty",key,{timeout:5000});
      assert(await page.isVisible("#chemNote"));
      assert.match(await page.textContent("#chemNote"),pattern);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    const history = new Map((await download(page,"#trackCSV")).map(r=>[r.step,r]));
    if (rounding) {
      await page.selectOption("#ty","centre_h2_sum_ratio",{timeout:5000});
      assert.match(await page.textContent("#chemNote"),/sign reversed/);
      for (const r of read(rounding)) {
        assert.equal(history.get(r.step).centre_h2_sum_ratio,r.ratio,"channel sum at "+r.step);
      }
    }
    for (const r of rows) {
      const h = history.get(r.step);
      for (const k of ["time_s","time_lo_s","M_hydrostatic","R_hydrostatic",
                        "M_surface","R_surface","Mdot_surface"]) assert.equal(h[k],r[k],r.step+" "+k);
      assert.equal(h.has_protostar,+(r.edge>0));
      assert.equal(h.central_criterion,+(r.rho>=1e-3 || (r.rho>=1e-4 && r.xH2<.25)));
      assert.equal(h.j_hydrostatic,r.core+1);
      assert.equal(h.j_surface,r.edge+1);
    }
    const faces = read(path.join(path.dirname(reference),"faces.csv"));
    const byStep = new Map(rows.map(r=>[r.step,r]));
    const imbalance = f=>{
      const [p,g,a] = [f.pressure,f.gravity,f.radiation].map(Math.fround);
      return Math.abs((p+g+a)/g);
    };
    for (const r of rows) {
      const h = history.get(r.step);
      const old = byStep.get(r.step-1);
      if (old) {
        const previous = faces.filter(f=>f.step===r.step && f.face<=old.core);
        assert.equal(previous.length,old.core);
        assert.equal(h.core_previous_extent,old.core ? Math.max(...previous.map(imbalance)) : NaN);
      }
      const core = faces.filter(f=>f.step===r.step && f.face<=r.core);
      assert.equal(core.length,r.core);
      if (!core.length) {
        assert(Number.isNaN(h.core_imbalance) && Number.isNaN(h.core_imbalance_face));
        assert(Number.isNaN(h.core_static_at_peak) && Number.isNaN(h.core_viscosity_at_peak));
        continue;
      }
      const values = core.map(imbalance);
      const peak = Math.max(...values);
      assert.equal(h.core_imbalance,peak);
      assert.equal(h.core_imbalance_face,core[values.indexOf(peak)].face);
      const chosen = core[values.indexOf(peak)];
      const [p,g,a,q] = [chosen.pressure,chosen.gravity,chosen.radiation,chosen.viscosity].map(Math.fround);
      assert.equal(h.core_static_at_peak,(p+g+a)/Math.abs(g));
      assert.equal(h.core_viscosity_at_peak,q/Math.abs(g));
      // Independent check from unrounded solver terms.
      assert.equal(Math.max(...core.map(f=>Math.abs((f.pressure+f.gravity+f.radiation)/f.gravity))),r.max_force_rel);
    }
    const n = faces.filter(f=>f.step===rows[0].step).length;
    const forces = await page.evaluate(({steps,n})=>RUNS[ST.run].frames.filter(f=>steps.includes(f.s.step))
      .flatMap(f=>Array.from({length:n},(_,k)=>[f.s.step,k+1,f.f.mom_radiation[k],
        f.f.mom_gravity[k],f.f.mom_pressure[k],f.f.mom_net[k],f.f.static_imbalance[k]])),
        {n,steps:rows.map(r=>r.step)});
    assert.deepEqual(forces,faces.map(r=>{
      const [a,g,p,m] = [r.radiation,r.gravity,r.pressure,r.momentum_per_mass].map(Math.fround);
      return [r.step,r.face,a,g,p,m,(p+g+a)/Math.abs(g)];
    }));
    assert.deepEqual(errors,[]);
    console.log({checks:rows.length,first:first.step,frames:history.size});
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
