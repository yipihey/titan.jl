// node test/explorer_wave.cjs 'RUN_URL&view=wave' [candidate.html] [velocity.csv]
// Runs 47, 54 and 55 require a velocity reference. Run 49 also checks plateau Mach numbers.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,candidate,velocities] = process.argv.slice(2);
(async()=>{
  const run = new URL(url).searchParams.get("run");
  const other = ["run47","run54","run55"].includes(run);
  if (other) assert(velocities);
  const reference = other ? [] : read(__dirname+"/../docs/verification/red/density/matched/fit-wave.csv");
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    if (run) assert.equal(await page.evaluate(()=>window.__ex.ST.run),run);
    if (new URL(url).searchParams.get("view")==="wave") {
      assert.equal(await page.inputValue("#ty"),"max_shell_u");
      assert.equal(await page.inputValue("#tx"),"step");
    }
    for (const key of ["max_shell_u","max_shell_u_zone"]) {
      await page.selectOption("#ty",key,{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/time between snapshots can hide peaks/);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    assert(await page.evaluate(()=>extremeZone([-2,-1,-1],true)===1 &&
      Number.isNaN(extremeZone([1,NaN,0],true))));
    for (const key of ["max_radial_mach","max_radial_mach_zone"]) {
      await page.selectOption("#ty",key,{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/First maximum over all shells/);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    const history = await download(page,"#trackCSV");
    if (velocities) {
      const expected = read(velocities);
      assert.equal(expected.length,history.length);
      for (const [i,r] of expected.entries()) {
        assert.equal(history[i].step,r.step);
        assert.equal(history[i].time_s,r.time_s);
        assert.equal(history[i].max_shell_u,r.max_shell_u);
        assert.equal(history[i].max_shell_u_zone,r.max_shell_u_zone);
      }
    }
    for (const r of reference) {
      const h=history.find(x=>x.step===r.step);
      assert.equal(r.exterior_out_msun,0);
      assert.equal(Math.max(0,h.max_radial_mach),r.plateau_out_max_mach);
    }
    const steps = other ? [history[0],history[Math.floor(history.length/2)],history.at(-1)].map(r=>r.step) : [0,26,27];
    for (const step of steps) {
      await page.evaluate(k=>{
        const {RUNS,ST,seek}=window.__ex;
        seek(RUNS[ST.run].frames.findIndex(f=>f.s.step===k));
      },step);
      const profile = await download(page,"#profileCSV");
      assert.equal(profile.length,200);
      const h=history.find(x=>x.step===step);
      if (!other) assert(step===0 ? h.max_radial_mach<0 : h.max_radial_mach>0);
      for (const p of profile) {
        assert.equal(p.step,step);
        assert.equal(p.radial_mach,Math.sign(p.u)*p.cv_mach);
      }
      assert.equal(Math.max(...profile.map(p=>p.radial_mach)),h.max_radial_mach);
      assert.equal(Math.max(...profile.map(p=>p.u)),h.max_shell_u);
      assert.equal(profile.find(p=>p.u===h.max_shell_u).zone,h.max_shell_u_zone);
      assert.equal(profile.find(p=>p.radial_mach===h.max_radial_mach).zone,h.max_radial_mach_zone);
    }
    assert(await page.evaluate(()=>signedMach(0,0)===0 &&
      [[NaN,1],[0,1],[1,-1],[1,NaN]].every(([u,m])=>Number.isNaN(signedMach(u,m)))));
    assert.deepEqual(errors,[]);
    console.log({frames:history.length,machReferences:reference.length,shells:600});
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
