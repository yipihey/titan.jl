// node test/explorer_hminus.cjs URL original.csv [candidate.html]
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
    page.on("pageerror",e=>errors.push(String(e)));
    if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    for (const name of ["max_hm_zone","max_hm_over_e"]) {
      await page.selectOption("#ty",name,{timeout:3000});
      assert(await page.isVisible("#chemNote"));
      assert.match(await page.textContent("#chemNote"),/trace approximation/);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    const history = await download(page,"#trackCSV");
    const samples = await page.evaluate(ref=>{
      const {RUNS,ST,PANELS} = window.__ex;
      const frames = RUNS[ST.run].frames;
      if (!PANELS.some(p=>p.c.some(c=>c[0]==="hm_over_e") && p.log && p.ref===1))
        throw Error("Missing trace panel");
      if (!Number.isNaN(hMinusRatio(1,0,NaN)) || !Number.isNaN(hMinusRatio(0,1,1)) ||
          !Number.isNaN(extremeZone([4,NaN],true)) || extremeZone([1,2,2],true)!==1)
        throw Error("Invalid missing or tied sample");
      return ref.map(({step,zone})=>{
        const f=frames.find(x=>x.s.step===step).f, i=zone-1;
        // Accumulated error in a product of four powers of ten. A
        // positive sum of mass fractions uses the larger log error.
        const scale = Math.abs(f.logrho[i])+Math.abs(f.logxHm[i])+Math.abs(f.logne[i])+
          Math.max(Math.abs(f.logXH[i]),Math.abs(f.logXD[i]));
        const bound = Math.expm1(Math.LN10*scale/(2**24-1))+32*Number.EPSILON;
        return [f.hm_over_e[i],bound];
      });
    },reference);
    let largest = 0;
    for (const [i,r] of reference.entries()) {
      const [value,bound]=samples[i];
      const err = Math.abs(value/(r.nHm/r.ne)-1);
      assert(Number.isFinite(value) && bound>0 && err<=bound,JSON.stringify({r,value,bound,err}));
      largest=Math.max(largest,err);
    }
    for (const step of [1,55,56,69]) {
      await page.evaluate(step=>{
        const {RUNS,ST,seek}=window.__ex;
        seek(RUNS[ST.run].frames.findIndex(f=>f.s.step===step));
      },step);
      const rows = await download(page,"#profileCSV");
      const peak = Math.max(...rows.map(r=>r.hm_over_e));
      const sample = history.find(r=>r.step===step);
      assert.equal(sample.max_hm_over_e,peak);
      assert.equal(sample.max_hm_zone,1+rows.findIndex(r=>r.hm_over_e===peak));
      if (step>=55) {
        assert.equal(sample.max_hm_zone,83);
        assert.equal(peak>1,step>=56);
      }
    }
    assert.deepEqual(errors,[]);
    console.log({samples:samples.length,largest});
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1});
