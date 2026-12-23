// node test/explorer_hd_ion.cjs 'URL?run=run110&view=hd' [candidate.html]
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {download} = require("./explorer_numeric_csv.cjs");
const [url,candidate] = process.argv.slice(2);

(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const result = await page.evaluate(()=>{
      const {RUNS,ST,seek,PANELS} = window.__ex;
      const run = RUNS[ST.run];
      if (!run.desc.hd_fractionation.includes("deuterium nuclei") ||
          !run.desc.hd_ion_quotient.includes("k52/k53") ||
          !PANELS.some(p=>p.c.some(([k])=>k==="hd_ion_quotient"))) throw Error("Missing HD definitions");
      for (const args of [[0,1,1,0],[1,0,1,1],[1,1,NaN,1],[1,1,1,2],[-1,1,1,1],[1,1,-1,1]])
        if (!Number.isNaN(hdIonQuotient(...args))) throw Error("Invalid input accepted");
      if (hdIonQuotient(.5,.25,.25,.5)!==2 || hdIonQuotient(0,1,1,1)!==0) throw Error("Wrong normalization");
      let zones=0, positive=0;
      for (const {f,n} of run.frames) for (let i=0;i<n;i++) {
        // Use unequal totals to check cancellation of the isotope ratio.
        const h=100000, d=3;
        const q=(d*f.xHD[i])*(h*f.xHp[i])/((h*f.xH2[i]/2)*(d*f.xDp[i]));
        const actual=f.hd_ion_quotient[i];
        if (Number.isFinite(q)) {
          if (!(Math.abs(actual-q)<=4*Number.EPSILON*q)) throw Error("Quotient mismatch");
          if (q>0) positive++;
        } else if (!Number.isNaN(actual)) throw Error("Expected gap");
        zones++;
      }
      seek(run.frames.length-1);
      return {zones,positive,run:ST.run};
    });
    assert.equal(result.run,new URL(url).searchParams.get("run"));
    assert(result.positive>0);
    await page.selectOption("#ty","centre_hd_ion_quotient",{timeout:4000});
    assert.match(await page.textContent("#chemNote"),/neutral HD fits/);
    await page.selectOption("#field","hd_ion_quotient",{timeout:4000});
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    const profile = await download(page,"#profileCSV");
    const history = await download(page,"#trackCSV");
    const h = history.find(x=>x.step===profile[0].step);
    assert(Number.isFinite(profile[0].hd_ion_quotient));
    assert.equal(h.centre_hd_ion_quotient,profile[0].hd_ion_quotient);
    assert.equal(h.peak_hd_ion_quotient,profile[h.peak_zone-1].hd_ion_quotient);
    assert.deepEqual(errors,[]);
    console.log(result);
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1});
