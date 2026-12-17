// node test/explorer_pressure_precision.cjs EXPLORER_ROOT moments.csv
const assert=require("node:assert/strict");
const {chromium}=require("playwright");
const {read,download}=require("./explorer_numeric_csv.cjs");
const [root,table]=process.argv.slice(2);

(async()=>{
  const rows=read(table), errors=[];
  const browser=await chromium.launch({headless:true,args:[
    "--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    page.on("pageerror",e=>errors.push(String(e)));
    for (const run of [88,92]) {
      await page.goto(root+"?run=run"+run+"&view=pressure-precision&step=77");
      await page.waitForFunction(()=>window.__ready);
      assert.equal(await page.inputValue("#ty"),"centre_pressure_precision");
      assert.match(await page.textContent("#chemNote"),/larger adjacent pressure/);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      const samples=await page.evaluate(()=>{
        const {RUNS,ST}=window.__ex;
        return RUNS[ST.run].frames.map(x=>[x.s.step,...[1,16,31].map(i=>x.f.pressure_precision[i-1])]);
      });
      const data=rows.filter(r=>r.run===run);
      assert.equal(data.length,3*(run===88?126:23));
      const history=await download(page,"#trackCSV");
      const profile=await download(page,"#profileCSV");
      assert.equal(profile[0].step,77);
      assert(Number.isNaN(profile.at(-1).pressure_precision));
      let worst=0;
      for (const {step,face,precision_over_g:expected} of data) {
        const value=samples.find(row=>row[0]===step)[1+[1,16,31].indexOf(face)];
        assert(value>0 && expected>0);
        worst=Math.max(worst,Math.abs(value/expected-1));
        if (face===1) assert.equal(history.find(r=>r.step===step).centre_pressure_precision,value);
        if (step===77) assert.equal(profile[face-1].pressure_precision,value);
      }
      // Require half a unit in the fourth decimal of the ratio to the
      // checkpoint result after reconstructing volumes from Float32 logs.
      assert(worst<=5e-5,String(worst));
      console.log(JSON.stringify({run,samples:data.length,worst}));
    }
    assert(await page.evaluate(()=>{
      const f={u:[1,1],cv_mach:[1,1],logrho:[-8,-8],logr_o:[0,1],
               cv_PtP:[0,0],mom_gravity:[-1,-2]};
      return pressurePrecision(f)[0]>0 &&
        [{u:[0,1]},{cv_mach:[1,0]},{logr_o:[1,1]},{mom_gravity:[0,0]}]
          .every(change=>Number.isNaN(pressurePrecision({...f,...change})[0]));
    }));
    assert.deepEqual(errors,[]);
  } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
