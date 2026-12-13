// node test/explorer_wave.cjs RUN49_URL [candidate.html]
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,candidate] = process.argv.slice(2);
(async()=>{
  const reference = read(__dirname+"/../docs/verification/red/density/matched/fit-wave.csv");
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    for (const key of ["max_radial_mach","max_radial_mach_zone"]) {
      await page.selectOption("#ty",key,{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/First maximum over all shells/);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    const history = await download(page,"#trackCSV");
    for (const r of reference) {
      const h=history.find(x=>x.step===r.step);
      assert.equal(r.exterior_out_msun,0);
      assert.equal(Math.max(0,h.max_radial_mach),r.plateau_out_max_mach);
    }
    for (const step of [0,26,27]) {
      await page.evaluate(k=>{
        const {RUNS,ST,seek}=window.__ex;
        seek(RUNS[ST.run].frames.findIndex(f=>f.s.step===k));
      },step);
      const profile = await download(page,"#profileCSV");
      assert.equal(profile.length,200);
      const h=history.find(x=>x.step===step);
      assert(step===0 ? h.max_radial_mach<0 : h.max_radial_mach>0);
      for (const p of profile) {
        assert.equal(p.step,step);
        assert.equal(p.radial_mach,Math.sign(p.u)*p.cv_mach);
      }
      assert.equal(Math.max(...profile.map(p=>p.radial_mach)),h.max_radial_mach);
      assert.equal(profile.find(p=>p.radial_mach===h.max_radial_mach).zone,h.max_radial_mach_zone);
    }
    assert(await page.evaluate(()=>signedMach(0,0)===0 &&
      [[NaN,1],[0,1],[1,-1],[1,NaN]].every(([u,m])=>Number.isNaN(signedMach(u,m)))));
    assert.deepEqual(errors,[]);
    console.log({frames:reference.length,shells:600});
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
