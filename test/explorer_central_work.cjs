// node test/explorer_central_work.cjs EXPLORER_ROOT work.csv
const {chromium} = require("playwright");
const assert = require("node:assert/strict");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,csv] = process.argv.slice(2);

(async()=>{
  const reference = read(csv), errors = [];
  const browser = await chromium.launch({headless:true,args:[
    "--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    page.on("pageerror",e=>errors.push(String(e)));
    for (const [nz,name,step] of [[71,"run80",164],[86,"run84",210]]) {
      await page.goto(url+"?run="+name+"&view=gravity-work&step="+step);
      await page.waitForFunction(()=>window.__ready);
      assert.equal(await page.inputValue("#ty"),"centre_gravity_drain");
      assert.equal(await page.evaluate(()=>{
        const {RUNS,ST}=window.__ex;
        return RUNS[ST.run].frames[ST.i].s.step;
      }),step);
      assert.match(await page.textContent("#chemNote"),/compression/);
      await page.selectOption("#ty","centre_gravity_release",{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/binding energy/);
      assert(await page.isVisible("#chemNote"));
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      const history = await download(page,"#trackCSV");
      const rows = reference.filter(r=>r.nz===nz);
      assert.equal(rows.length,nz===71 ? 36 : 80);
      for (const [key,target] of [["centre_gravity_drain","measured"],["centre_gravity_release","binding"]]) {
        const differences = rows.map(r=>{
          const h = history.find(v=>v.step===r.step);
          return Math.abs(h[key]/r[target]-1);
        });
        // Demand half a unit at the fourth decimal of the ratio to
        // the full-precision result after Float32 export and CSV download.
        const worst = Math.max(...differences);
        console.log(name,key,rows.length,worst);
        assert(worst<=5e-5);
      }
      assert.equal(history.find(h=>h.centre_gravity_drain>=1).step,step);
    }
    assert(await page.evaluate(()=>{
      const f = {logrho:[-7,-7,-7],logr_o:[0,Math.log10(1.5),Math.log10(2)],u:[-1],cv_mach:[1]};
      const core = {rho:1e-7,r:2*R_SUN_CM};
      // Both components release exactly the kinetic power at b/r=3/2.
      return Math.abs(centralWork(f,core).centre_gravity_release-1)<4*Number.EPSILON &&
        !centralWork(f,{...core,r:R_SUN_CM}) && !centralWork({...f,u:[0]},core) &&
        !centralWork({...f,u:[1]},core) && !centralWork({...f,cv_mach:[0]},core) &&
        !centralWork({...f,logrho:[-7,-7]},core) && !centralWork({...f,logr_o:[0,0,1]},core);
    }));
    assert.deepEqual(errors,[]);
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
