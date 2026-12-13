// node test/explorer_hd.cjs 'URL?run=run56&view=hd' reference.csv [candidate.html]
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,file,candidate] = process.argv.slice(2);
(async()=>{
  const reference = read(file);
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>{errors.push(String(e));console.error(e)});
    if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#ty"),"centre_hd_fractionation");
    assert.equal(await page.inputValue("#tx"),"step");
    await page.evaluate(()=>{
      for (const [a,b] of [[NaN,1],[1,NaN],[1,0],[0,0],[1.01,1],[-1,1],[1,1.01]]) {
        if (!Number.isNaN(hdFractionation(a,b))) throw Error("Invalid fraction accepted");
      }
      if (hdFractionation(0,0.1)!==0 || hdFractionation(1,.25)!==4) throw Error("Invalid ratio");
    });
    for (const key of ["centre_xHD","peak_xHD","peak_hd_fractionation","centre_hd_fractionation"]) {
      await page.selectOption("#ty",key,{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/deuterium nuclei/);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    const history = await download(page,"#trackCSV");
    let worst = 0, zones = 0, exports = 1;
    for (const step of new Set(reference.map(r=>r.step))) {
      // Chromium dropped the 11th rapid download. Space bursts of 10
      // by one second, keeping the same checks on every selected frame.
      if (exports++ % 10 === 0) await page.waitForTimeout(1000);
      const h = history.find(r=>r.step===step);
      await page.evaluate(k=>{
        const {RUNS,ST,seek}=window.__ex;
        seek(RUNS[ST.run].frames.findIndex(fr=>fr.s.step===k));
      },step);
      const profile = await download(page,"#profileCSV").catch(e=>{
        throw Error("Profile download at step "+step,{cause:e});
      });
      const rows = reference.filter(r=>r.step===step);
      assert.equal(profile.length,rows.length);
      for (const r of rows) {
        const p = profile[r.zone-1];
        assert.equal(p.step,r.step);
        assert.equal(p.zone,r.zone);
        assert.equal(h.time_s,r.time_s);
        assert.equal(h.time_lo_s,r.time_lo_s);
        assert.equal(h.peak_zone,r.peak_zone);
        assert.equal(p.xHD,Math.fround(r.xHD));
        assert.equal(p.xH2,Math.fround(r.xH2));
        assert.equal(p.hd_fractionation,p.xH2>0 ? p.xHD/p.xH2 : NaN);
        if (r.ratio>0 && Math.min(r.xHD,r.xH2)>=2**-126) {
          // One rounding for each normal Float32 input and a double division.
          const err = Math.abs(p.hd_fractionation/r.ratio-1);
          assert(err<=2/(2**24-1)+2*Number.EPSILON);
          worst = Math.max(worst,err);
        }
        for (const [site,i] of [["centre",1],["peak",r.peak_zone]]) if (r.zone===i) {
          assert.equal(h[site+"_xHD"],p.xHD);
          assert.equal(h[site+"_hd_fractionation"],p.hd_fractionation);
        }
        zones++;
      }
    }
    assert(zones>0);
    assert.deepEqual(errors,[]);
    console.log({zones,worst});
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1});
