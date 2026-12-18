// node test/explorer_accretion.cjs RUN_96_URL surface.csv
const assert = require("node:assert/strict");
const {join,dirname} = require("node:path");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,path] = process.argv.slice(2);
const fields = ["surface_growth","surface_flow","surface_shift","surface_start_step",
                "surface_flow_radius","surface_inflow_rate"];

(async()=>{
  const reference = read(path);
  assert.equal(reference.length,423);
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    const target = new URL(url);
    target.searchParams.set("view","accretion");
    await page.goto(target.href);
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#ty"),"@accretion");
    assert.equal(await page.inputValue("#tx"),"step");
    assert(await page.isVisible("#accretionInfo"));
    assert.match(await page.textContent("#trv"),/step 585 .*since step 577/);
    const tests = await page.evaluate(()=>{
      const a = {has_protostar:1,step:1,time_s:1,dt_s:1,M_surface:3,R_surface:2,
                 R_accretion_shock:3,M_enclosed_shock:5};
      const b = {...a,time_s:2,step:2,R_surface:3,M_surface:6};
      const sample = change => surfaceInterval(a,{...b,...change})?.shift;
      const cases = [sample({}),sample({time_s:3}),sample({step:3}),sample({has_protostar:0}),
        sample({R_surface:4}),sample({R_surface:3.0000000000000004}),
        sample({R_surface:1,R_accretion_shock:2,M_surface:1,M_enclosed_shock:0})];
      const f = [a,b,{...b,step:4,time_s:4},{...b,step:5,time_s:5,M_surface:5}].map(s=>({s}));
      surfaceHistory(f);
      const appended = f.map(fr=>({...fr.s}));
      const growing = f.slice(0,2).map(({s})=>({s:{...s}}));
      surfaceHistory(growing);
      growing.push(...f.slice(2).map(({s})=>({s:{...s}})));
      surfaceHistory(growing);
      if (!appended.every((s,i)=>Object.keys(surfaceLabels).every(k=>Object.is(s[k],growing[i].s[k]))))
        throw Error("Changed surface history after append");
      f[1].s.time_s=4;
      surfaceHistory(f);
      const record = {j_surface:2,M_surface:2,R_surface:1};
      const fixed = (r,m) => {
        const s = {};
        fixedSurfaceChange(record,{s,f:{logr_o:[r],logm_o:[m]}});
        return s.surface_fixed_change;
      };
      if (fixed(0,1)!==8 || fixed(1,1)!==undefined ||
          fixed(0,Math.fround(Math.log10(2)))!==undefined) throw Error("Fixed radius mismatch");
      return {cases,growth:appended.map(s=>s.surface_growth),start:appended[3].surface_start_step,
              outflow:appended[3].surface_inflow_rate,
              cleared:Object.keys(surfaceLabels).every(k=>Number.isNaN(f[1].s[k]))};
    });
    assert.deepEqual(tests.cases,[2,undefined,undefined,undefined,undefined,undefined,undefined]);
    assert.deepEqual(tests.growth,[NaN,3,NaN,-1]);
    assert.equal(tests.start,4);
    assert.equal(tests.outflow,-31557600);
    assert(tests.cleared);
    const history = new Map((await download(page,"#trackCSV")).map(s=>[s.step,s]));
    for (const row of reference) {
      assert.equal(history.get(row.step).surface_step_flow,row.flow_solar);
      assert.equal(history.get(row.step).surface_step_shift,row.selection_solar);
    }
    const fixed = ["surface_fixed_change","surface_fixed_radius","surface_fixed_error"];
    for (const key of fixed) {
      await page.selectOption("#ty",key);
      assert.match(await page.textContent("#chemNote"),/Float32/);
    }
    const profiles = read(join(dirname(path),"profiles.csv")).filter(r=>r.face===18 && r.step>=577);
    assert.equal(profiles.length,10);
    for (const r of profiles.slice(1)) {
      const h = history.get(r.step);
      assert.equal(h.surface_fixed_radius,r.radius_solar);
      assert(Math.abs(h.surface_fixed_change-(r.enclosed_solar-profiles[0].enclosed_solar))
        <= h.surface_fixed_error,"Fixed-radius change at "+r.step);
    }
    for (const key of fields) {
      assert(Number.isNaN(history.get(577)[key]));
      await page.selectOption("#ty",key);
      assert.match(await page.textContent("#chemNote"),/restart the sums/);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      for (const row of reference) {
        const delta = Math.abs(history.get(row.step)[key]-row[key]);
        // The reference sums exact binary rationals. Four switches plus
        // the final subtraction give up to five rounded operations.
        assert(delta<=5*Number.EPSILON*Math.abs(row[key]),key+" at "+row.step);
      }
    }
    await page.click("#accretionCompare");
    assert(await page.isVisible("#fixedMassKey"));
    assert.match(await page.textContent("#trv"),/fixed /);
    const chart = page.locator("#track");
    const before = await chart.boundingBox();
    await page.mouse.move(before.x+before.width/2,before.y+before.height/2);
    assert.deepEqual(await chart.boundingBox(),before);
    await page.setViewportSize({width:1280,height:900});
    await page.waitForFunction(()=>document.querySelector("#track").clientWidth>400);
    assert(await page.isVisible("#accretionInfo"));
    assert.deepEqual(errors,[]);
    console.log("Verified",reference.length,"intervals and",fields.length+fixed.length,"tracks on",history.size,"frames");
  } finally {
    await browser.close();
  }
})().catch(e=>{console.error(e);process.exitCode=1;});
