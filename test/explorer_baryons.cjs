// node test/explorer_baryons.cjs [100-zone Float32 signed errors at archived step 1425]
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const {download} = require("./explorer_numeric_csv.cjs");
const profile = process.argv[2] ? new Float32Array(Uint8Array.from(fs.readFileSync(process.argv[2])).buffer)
                                : Float32Array.from({length:100},(_,i)=>i===21?3.508073958e-6:0);
const n=profile.length;
const fields=["logr","logm","logT","logrho","baryon_error"].map(k=>[k,k]);
const scalars=["step","t_yr","dt_s","T_c","logn_c"];
const inputs=[[1e-9,-2e-8,2e-8],[NaN,3e-9],profile];
const buf=new Float32Array(n*fields.length*inputs.length);
const frames=inputs.map((errors,i)=>{
  const start=i*n*fields.length;
  for(let j=0;j<n;j++) {
    buf[start+j]=j/50;
    buf[start+n+j]=j/60;
    buf[start+2*n+j]=6;
  }
  buf.set(errors,start+4*n);
  return {n,off:4*start,s:[1423+i,i,1,1e6,20]};
});
(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    page.setDefaultTimeout(6000);
    const errors=[];
    page.on("pageerror",e=>{errors.push(e.message);console.error(e.stack)});
    await page.route("**/*",r=>{
      const path=new URL(r.request().url()).pathname;
      if(path==="/") return r.fulfill({path:"explorer/index.html",contentType:"text/html"});
      if(path.endsWith("runs.json")) return r.fulfill({json:{runs:[{name:"run1",frames:3,nz:n,step:1425,perf:false,status:"done"}]}});
      if(path.endsWith("frames.json")) return r.fulfill({json:{fields,scalars,frames}});
      if(path.endsWith("frames.f32")) return r.fulfill({body:Buffer.from(buf.buffer)});
      return r.fulfill({status:404});
    });
    await page.goto("http://localhost/?run=run1&step=1425");
    await page.waitForFunction(()=>window.__ready);
    await page.evaluate(()=>window.__ex.setTab("nuc",false));
    await page.click("#baryonPeak");
    assert.equal(await page.inputValue("#zone"),"22");
    assert.equal(await page.inputValue("#field"),"baryon_error");
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    const rows=await download(page,"#profileCSV");
    assert.deepEqual(rows.map(r=>r.baryon_error),Array.from(profile));
    const history=await download(page,"#trackCSV");
    assert.equal(history[0].baryon_zone,2);
    assert.equal(history[0].baryon_peak,Math.fround(-2e-8));
    assert(Number.isNaN(history[1].baryon_peak) && Number.isNaN(history[1].baryon_zone));
    assert.equal(history[2].baryon_zone,22);
    assert.equal(history[2].baryon_peak,profile[21]);
    assert.deepEqual(errors,[]);
    console.log("Verified",n,"shells and 3 history rows");
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1});
