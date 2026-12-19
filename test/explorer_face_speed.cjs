// Compare phone-size probe, history and export with native face velocities.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const {download} = require("./explorer_numeric_csv.cjs");
const [url,table,zoneText,stepText] = process.argv.slice(2);
const zone=Number(zoneText), step=Number(stepText);
const truth=JSON.parse(fs.readFileSync(table,"utf8"));

(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    page.setDefaultTimeout(18000);
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const result=await page.evaluate(({truth,zone,step})=>{
      const {RUNS,ST,seek}=window.__ex;
      const frames=RUNS[ST.run].frames;
      const test=faceSpeeds([1,-2,NaN,4]);
      if (test.u_outer_est[0]!==2 || test.u_outer_est[1]!==-6 ||
           !Number.isNaN(test.u_outer_est[3]) || !Number.isNaN(test.u_outer_width[3]))
        throw Error("Missing sample handling failed");
      const zero=faceSpeeds([0,0]);
      if (zero.u_outer_width[0]!==2**-149 || zero.u_outer_width[1]<2**-148)
        throw Error("Zero spacing");
      let count=0,maxError=0,maxRatio=0,uncertain=0;
      for(const fr of frames) {
        const ref=truth[fr.s.step];
        if (!ref) continue;
        const {u_outer_est:v,u_outer_width:w}=fr.f;
        if (!v || !w || ref.length!==v.length || v.length!==w.length)
          throw Error("Expected estimated outer velocities");
        for(let i=0;i<v.length;i++) {
          const err=Math.abs(v[i]-ref[i]);
          if (!(err<=w[i] && Number.isFinite(w[i]) && w[i]>0 && (!i || w[i]>=w[i-1])))
            throw Error("Inconsistent width at "+fr.s.step+" face "+(i+1));
          if (Math.abs(v[i])<=w[i]) uncertain++;
          maxError=Math.max(maxError,err);
          maxRatio=Math.max(maxRatio,err/w[i]);
          count++;
        }
      }
      const idx=frames.findIndex(fr=>fr.s.step===step);
      if (idx<0) throw Error("Missing step");
      seek(idx);
      const {u_outer_est:v,u_outer_width:w,logm_o:m}=frames[idx].f;
      return {count,maxError,maxRatio,uncertain,estimate:v[zone-1],width:w[zone-1],
              mass:10**m[zone-1]};
    },{truth,zone,step});
    assert.equal(result.count,Object.values(truth).reduce((n,x)=>n+x.length,0));
    const chart=page.locator(".prof").filter({hasText:"Outer face velocity estimate"});
    assert.equal(await chart.count(),1);
    assert(await chart.locator("canvas").isVisible());
    await page.fill("#zone",String(zone));
    await page.selectOption("#field","u_outer_est");
    assert.match(await page.textContent("#sample"),/±/);
    assert.match(await page.textContent("#definition"),/starting at zero/i);
    const csv=await download(page,"#profileCSV");
    assert.equal(csv[zone-1].u_outer_est,result.estimate);
    assert.equal(csv[zone-1].u_outer_width,result.width);
    await page.click("#trackZone");
    const history=await download(page,"#trackCSV");
    const key="zone_"+zone+"_u_outer_est";
    assert.equal(history.find(r=>r.step===step)[key],result.estimate);
    await page.fill("#massTarget",String(result.mass));
    await page.click("#trackMass");
    const massSeries=await download(page,"#trackCSV");
    assert.equal(massSeries.find(r=>r.step===step).mass_u_outer_est,result.estimate);
    await page.evaluate(()=>window.__ex.refresh());
    await page.waitForFunction(()=>window.__ready);
    assert.deepEqual(await page.evaluate(({step,zone})=>{
      const {RUNS,ST}=window.__ex;
      const f=RUNS[ST.run].frames.find(fr=>fr.s.step===step).f;
      return [f.u_outer_est[zone-1],f.u_outer_width[zone-1]];
    },{step,zone}),[result.estimate,result.width]);
    assert.deepEqual(errors,[]);
    console.log(JSON.stringify(result));
  } finally {
    await browser.close();
  }
})().catch(e=>{console.error(e.message);process.exitCode=1;});
