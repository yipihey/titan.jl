// Compare loaded outer-face optical luminosities with signed HDF5 measurements.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,file,candidate] = process.argv.slice(2);
(async()=>{
  const browser = await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",err=>errors.push(String(err)));
    if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready,null,{timeout:90000});
    const rows = read(file);
    let maxError=0, count=0;
    for (const i of [0,Math.floor(rows.length/2),rows.length-1]) {
      const ref=rows[i];
      await page.evaluate(step=>{
        const {RUNS,ST,seek}=window.__ex;
        const idx=RUNS[ST.run].frames.findIndex(x=>x.s.step===step);
        if (idx<0) throw Error("Missing frame "+step);
        seek(idx);
      },ref.step);
      await page.waitForFunction(step=>{
        const {RUNS,ST}=window.__ex, fr=RUNS[ST.run].frames[ST.i];
        return fr.s.step===step && !!fr.f.logLface_2;
      },ref.step);
      const profile=await download(page,"#profileCSV");
      for (const k of [125,162,169]) {
        const p=profile[k-1];
        assert.equal(p.step,ref.step);
        assert.equal(p.zone,k);
        const error=Math.abs(10**p.logLface_2/Math.abs(ref["L"+k])-1);
        // Independent Float32 rounding of log r, log |F|/c and log |L|.
        const bound=Math.expm1(Math.LN10*2**-24*
          (2*Math.abs(p.logr_o)+Math.abs(p.logFc_2)+Math.abs(p.logLface_2))/(1-2**-24));
        assert(error<=bound,JSON.stringify({k,error,bound}));
        maxError=Math.max(error,maxError); count++;
      }
    }
    assert(await page.getByText("Outer face group luminosity",{exact:false}).first().isVisible());
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    assert.deepEqual(errors,[]);
    console.log({count,maxError});
  } finally { await browser.close(); }
})().catch(e=>{ console.error(e);process.exitCode=1; });
