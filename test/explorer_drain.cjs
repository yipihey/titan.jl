// Run against the Run 108 archive and independently reconstructed Float64 rates.
const assert=require("node:assert/strict");
const fs=require("node:fs");
const {chromium}=require("playwright");
const {read,download}=require("./explorer_numeric_csv.cjs");
const [url,history,html]=process.argv.slice(2);
(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    page.setDefaultTimeout(20000);
    if (html) await page.route("**/*",route=>route.request().resourceType()==="document"
      ? route.fulfill({contentType:"text/html",body:fs.readFileSync(html)}) : route.continue());
    await page.goto(url+"?run=run108&view=draining&step=624&zone=63");
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#field"),"density_rate_est");
    assert.equal(await page.inputValue("#zone"),"63");
    const rows=read(history).filter(r=>r.run===108 && Number.isFinite(r.bdf));
    assert.equal(rows.length,17);
    const result=await page.evaluate(rows=>{
      const {RUNS,ST}=window.__ex;
      const frames=RUNS[ST.run].frames;
      let flow=0,rate=0,compression=0,advection=0;
      for (const r of rows) {
        const f=frames.find(fr=>fr.s.step===r.step).f,i=r.k-1;
        if (f.inflow_inner_est[0]!==0 || Number.isFinite(f.density_rate_est.at(-1)) ||
            f.inflow_inner_est[i]!==f.inflow_outer_est[i-1]) throw Error("Invalid face alignment");
        const rel=(a,b)=>Math.abs(a/b-1);
        flow=Math.max(flow,rel(f.inflow_inner_est[i],-r.inner),rel(f.inflow_outer_est[i],-r.outer));
        rate=Math.max(rate,rel(f.density_rate_est[i],r.rate));
        compression=Math.max(compression,rel(f.compression_rate_est[i],r.compression));
        advection=Math.max(advection,rel(f.advection_rate_est[i],r.advection));
      }
      const f=frames.find(fr=>fr.s.step===624).f;
      return {flow,rate,compression,advection,value:f.density_rate_est[62]};
    },rows);
    console.log(result);
    assert.ok(result.value<0 && result.flow<0.001 && result.rate<0.01 &&
              result.compression<0.01 && result.advection<0.01);
    const profile=await download(page,"#profileCSV");
    assert.equal(profile[62].density_rate_est,result.value);
    await page.click("#trackZone");
    const track=await download(page,"#trackCSV");
    assert.equal(track.find(r=>r.step===624).zone_63_density_rate_est,result.value);
    assert.deepEqual(errors,[]);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
