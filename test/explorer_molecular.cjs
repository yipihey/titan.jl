// node test/explorer_molecular.cjs RUN_URL molecular.csv [candidate.html]
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,reference,candidate] = process.argv.slice(2);

(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    const target = new URL(url);
    target.searchParams.set("view","molecular");
    if (candidate) await page.route(target.href,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(target.href);
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#ty"),"molecular_mass");
    if (target.searchParams.has("step")) {
      const selected=await page.evaluate(()=>{
        const {ST,RUNS}=window.__ex;
        return RUNS[ST.run].frames[ST.i].s.step;
      });
      assert.equal(selected,Number(target.searchParams.get("step")));
    }
    for (const key of ["mass","radius","zones"]) {
      await page.selectOption("#ty","molecular_"+key,{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/at least half the hydrogen nuclei/);
      assert(await page.isVisible("#chemNote"));
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    const history = new Map((await download(page,"#trackCSV")).map(r=>[r.step,r]));
    const rows = read(reference).map(r=>"core_shells" in r ?
      {...r,profile_zones:r.core_shells,profile_boundary_msun:r.core_msun,profile_boundary_cm:r.core_cm} : r);
    assert(rows.some(r=>r.profile_zones===0) && rows.some(r=>r.profile_zones>0));
    const round = x=>x===0 ? 0 : 10**Math.fround(Math.log10(x));
    for (const row of rows) {
      const s = history.get(row.step);
      assert.equal(s.time_s,row.time_s);
      assert.equal(s.molecular_zones,row.profile_zones);
      assert.equal(s.molecular_mass,round(row.profile_boundary_msun));
      assert.equal(s.molecular_radius,round(row.profile_boundary_cm/6.957e10)*6.957e10);
    }
    assert(await page.evaluate(()=>{
      const extent = (xH2,logm_o=[0,1,2])=>molecularCore({xH2,logm_o,logr_o:[1,2,3]});
      return extent([.5,.4,.9]).molecular_zones===1 &&
        extent([.4,.5,.6]).molecular_mass===0 && extent([.9,.8,.5]).molecular_zones===3 &&
        Number.isNaN(extent([.6,.4,NaN]).molecular_mass) &&
        Number.isNaN(extent([1.1,.7,.8]).molecular_mass) &&
        Number.isNaN(extent([.5,.4,.3],[NaN,1,2]).molecular_radius);
    }));
    assert.deepEqual(errors,[]);
    console.log({frames:history.size,checked:rows.length});
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
