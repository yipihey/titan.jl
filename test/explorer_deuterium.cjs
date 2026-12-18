// Compare phone controls, reload and the history CSV to decoded checkpoints.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");

(async()=>{
  const [base,file,html]=process.argv.slice(2);
  const expected=read(file);
  const target=new URL(base);
  target.searchParams.set("view","deuterium");
  target.searchParams.set("step",expected[1].step);
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(String(e)));
    await page.route(target.href,route=>route.fulfill({path:html,contentType:"text/html"}));
    await page.goto(target.href);
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#ty"),"surface_D_mass",errors.join("\n"));
    assert.equal(await page.evaluate(()=>RUNS[ST.run].frames[ST.i].s.step),expected[1].step);
    const table=new Map((await download(page,"#trackCSV")).map(s=>[s.step,s]));
    function check(value,ref,error) {
      if (!Number.isFinite(ref)) return assert(Number.isNaN(value));
      assert(Math.abs(value-ref)<=error,`${value} vs ${ref} ± ${error}`);
    }
    for (const r of expected) {
      const s=table.get(r.step);
      assert.equal(s.j_surface,r.j_surface);
      check(s.surface_D_mass,r.mass,s.surface_D_error);
      check(s.surface_D_mass,r.volume_mass,s.surface_D_error);
      check(s.surface_D_fraction,r.fraction,s.surface_D_error/s.M_surface);
      check(s.surface_D_fixed,r.fixed,s.surface_D_fixed_error);
      check(s.surface_D_shift,r.shift,s.surface_D_shift_error);
    }
    if (table.has(575)) assert(Number.isNaN(table.get(575).surface_D_mass));
    for (const key of ["surface_D_fraction","surface_D_fixed","surface_D_shift","surface_D_mass"]) {
      await page.tap(`[data-fuel="${key}"]`);
      assert.equal(await page.inputValue("#ty"),key);
      assert.match(await page.textContent("#chemNote"),/Deuterium/);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    assert(await page.evaluate(()=>{
      // Inhomogeneous material, sparse frames, an unresolved change,
      // an unreported abundance and duplicate exported mass faces.
      const sample=(step,t)=>({s:{step,time_s:t,time_lo_s:0,dt_s:1,
        R_surface:2,M_surface:4,j_surface:3,has_protostar:1},
        f:{logr_o:[0,Math.fround(Math.log10(2))],logm_o:[0,Math.fround(Math.log10(4))],
           logXD:[-1,-2]}});
      const frames=[sample(1,0),sample(2,1),sample(4,3),sample(5,4),sample(6,5),sample(7,6)];
      frames[2].f.logXD[1]=-3;
      frames[3].f.logXD[0]=NaN;
      frames[4].f.logm_o[0]=frames[4].f.logm_o[1];
      frames[5].f.logXD.fill(-4);
      fuelHistory(frames);
      const [a,b,c,d,e,f]=frames.map(f=>f.s);
      return Math.abs(a.surface_D_mass-.13)<=a.surface_D_error &&
        b.surface_D_shift===0 && Number.isNaN(b.surface_D_fixed) &&
        c.surface_D_mass>0 && Number.isNaN(c.surface_D_fixed) &&
        Number.isNaN(d.surface_D_mass) && Number.isNaN(e.surface_D_mass) &&
        f.surface_D_fraction===10**-4 && Number.isNaN(f.surface_D_fixed);
    }));
    await page.reload();
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#ty"),"surface_D_mass");
    assert.deepEqual(errors,[]);
    console.log(expected.map(x=>x.step),"fuel verified");
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
