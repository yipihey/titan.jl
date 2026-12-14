// node test/explorer_destruction.cjs RUN_URL convection.csv [candidate.html]
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,reference,candidate] = process.argv.slice(2);
(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    const target = new URL(url);
    target.searchParams.set("view","dissociation");
    if (candidate) await page.route(target.href,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(target.href);
    await page.waitForFunction(()=>window.__ready);
    const run = target.searchParams.get("run");
    if (run) assert.equal(await page.evaluate(()=>window.__ex.ST.run),run);
    assert.equal(await page.inputValue("#ty"),"destruction_mass");
    for (const key of ["mass","radius","zones"]) {
      await page.selectOption("#ty","destruction_"+key,{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/excluding transport/);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    const history = new Map((await download(page,"#trackCSV")).map(r=>[r.step,r]));
    const rows = read(reference);
    let checks = 0;
    for (const step of new Set(rows.map(r=>r.step))) {
      const shells = rows.filter(r=>r.step===step);
      assert.equal(shells.length,99);
      const n = shells.findIndex(r=>r.chemical_dxH2_s>=0);
      assert(n>=0); // First nonnegative shell must be present in the reference.
      const sample = history.get(step);
      assert.equal(sample.time_s,shells[0].time_s);
      assert.equal(sample.destruction_zones,n);
      const mass = shells.slice(0,n).reduce((a,r)=>a+r.dm_g,0)/1.98847e33;
      const radius = n ? shells[n-1].r_outer_cm : 0;
      // Match Float32 rounding of the stored base-ten logarithms.
      const saved = x=> x===0 ? 0 : 10**Math.fround(Math.log10(x));
      assert.equal(sample.destruction_mass,saved(mass));
      assert.equal(sample.destruction_radius,saved(radius/6.957e10)*6.957e10);
      checks++;
    }
    assert(checks);
    // Separate the two transitions. The same absolute step can be on
    // opposite sides of the reversal in these two cloud calculations.
    const transition = run==="run57" ? [[185,0],[186,41],[187,42],[192,44]] :
      [[173,0],[174,40],[175,41]];
    for (const [step,count] of transition) assert.equal(history.get(step).destruction_zones,count);
    assert(await page.evaluate(()=>{
      const count = (rates,mass=[0,1,2])=>destructionCore({h2_rate_net:rates,logm_o:mass,logr_o:[1,2,3]}).destruction_zones;
      return count([-1,0,-1])===1 && count([0,-1,-1])===0 && count([-1,-1,-1])===3 &&
        Number.isNaN(count([-1,1,NaN])) && Number.isNaN(count([-1,1,1],[NaN,1,2]));
    }));
    assert.deepEqual(errors,[]);
    console.log({checks,frames:history.size});
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
