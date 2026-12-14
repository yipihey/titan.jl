// node test/explorer_surface.cjs RUN56_URL surface.csv
const assert = require("node:assert/strict");
const path = require("node:path");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,reference] = process.argv.slice(2);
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
    assert.equal(await page.inputValue("#ty"),"has_protostar");
    assert.equal(await page.inputValue("#tx"),"step");
    const rows = read(reference);
    const first = rows.find(r=>r.edge>0);
    assert(first.M_hydrostatic>0 && first.M_hydrostatic<0.0005);
    assert.equal(await page.evaluate(()=>RUNS[ST.run].frames[ST.i].s.step),first.step);
    assert((await page.textContent("#chips")).includes(first.M_hydrostatic.toExponential(2)+" M☉"));
    for (const [key,pattern] of [["has_protostar",/sampled diagnostic/],
        ["M_hydrostatic",/hydrostatic balance/],["M_surface",/change of face/],
        ["R_accretion_shock",/finer grids/],["Mdot_surface",/two faces outside/]]) {
      await page.selectOption("#ty",key,{timeout:5000});
      assert(await page.isVisible("#chemNote"));
      assert.match(await page.textContent("#chemNote"),pattern);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    const history = new Map((await download(page,"#trackCSV")).map(r=>[r.step,r]));
    for (const r of rows) {
      const h = history.get(r.step);
      for (const k of ["time_s","time_lo_s","M_hydrostatic","R_hydrostatic",
                        "M_surface","R_surface","Mdot_surface"]) assert.equal(h[k],r[k],r.step+" "+k);
      assert.equal(h.has_protostar,+(r.edge>0));
      assert.equal(h.j_hydrostatic,r.core+1);
      assert.equal(h.j_surface,r.edge+1);
    }
    const faces = read(path.join(path.dirname(reference),"faces.csv"));
    const forces = await page.evaluate(steps=>RUNS[ST.run].frames.filter(f=>steps.includes(f.s.step))
      .flatMap(f=>Array.from({length:24},(_,k)=>[f.s.step,k+1,f.f.mom_radiation[k],
        f.f.mom_gravity[k],f.f.mom_pressure[k],f.f.mom_net[k]])),rows.map(r=>r.step));
    assert.deepEqual(forces,faces.map(r=>[r.step,r.face,...[r.radiation,r.gravity,r.pressure,
      r.momentum_per_mass].map(Math.fround)]));
    assert.deepEqual(errors,[]);
    console.log({checks:rows.length,first:first.step,frames:history.size});
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
