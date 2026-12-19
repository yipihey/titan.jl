// node test/explorer_cooling.cjs EXPLORER_URL profiles.csv [candidate.html]
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,file,candidate] = process.argv.slice(2);

// Half a Float32 spacing in each log radius bounds the error in its
// cube. Include the input conversion, powers, products and final sums.
function cubeBound(r) {
  return r ? r**3*Math.expm1(3*Math.LN10*Math.abs(Math.log10(r/6.957e10))*2**-24) : 0;
}
(async()=>{
  const reference = read(file);
  const browser = await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    for (const name of ["cooling_zone","cooling_share","cooling_power"]) {
      await page.selectOption("#ty",name,{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/positive shell losses/);
      assert(await page.isVisible("#chemNote"));
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    const history = await download(page,"#trackCSV");
    let count=0, largest=0;
    for (const step of new Set(reference.map(r=>r.step))) {
      await page.evaluate(k=>{
        const {RUNS,ST,seek}=window.__ex;
        seek(RUNS[ST.run].frames.findIndex(f=>f.s.step===k));
      },step);
      const profile = await download(page,"#profileCSV");
      const ref = reference.filter(r=>r.step===step);
      assert.equal(profile.length,ref.length);
      const total = ref.reduce((s,r)=>s+Math.max(0,r.power),0);
      let a=0;
      const bounds=ref.map(r=>{
        const b=r.outer_cm;
        const bound=(cubeBound(a)+cubeBound(b))/(b**3-a**3)+32*Number.EPSILON;
        a=b;
        return bound;
      });
      const worst=Math.max(...bounds);
      assert(worst<1 && total>0);
      let peak=0;
      for (const [i,r] of ref.entries()) {
        const p=profile[i];
        assert.equal(p.step,step); assert.equal(p.zone,r.zone);
        const delta=r.power ? Math.abs(p.h2_shell_power/r.power-1) : Math.abs(p.h2_shell_power);
        assert(delta<=bounds[i],JSON.stringify({step,i,delta,bound:bounds[i]}));
        const share=Math.max(0,r.power)/total;
        const bound=(bounds[i]+worst)/(1-worst)+profile.length*Number.EPSILON;
        assert(Math.abs(p.h2_cooling_share-share)<=share*bound);
        if (r.power>ref[peak].power) peak=i;
        largest=Math.max(largest,delta); count++;
      }
      const h=history.find(r=>r.step===step);
      assert.equal(h.cooling_zone,ref[peak].zone);
      assert.equal(h.cooling_share,profile[peak].h2_cooling_share);
      assert.equal(h.cooling_power,profile[peak].h2_shell_power);
      const label=await page.textContent("#coolingPeak");
      assert(label.startsWith(await page.inputValue("#run") + " · step " + step));
      assert(label.includes("zone " + h.cooling_zone + " (" + (100*h.cooling_share).toFixed(2) + "%)"));
      await page.tap("#coolingPeak",{timeout:3000});
      assert.equal(+(await page.inputValue("#zone")),h.cooling_zone);
      assert.equal(await page.inputValue("#field"),"h2_cooling_share");
      assert.equal(await page.textContent("#sample"),h.cooling_share.toPrecision(9));
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    assert(await page.evaluate(()=>{
      const invalid = [
        {logr_o:[0,1],h2_line_net:[0,-1]},
        {logr_o:[0,0],h2_line_net:[1,1]},
        {logr_o:[0,1],h2_line_net:[NaN,1]}
      ];
      return invalid.every(f=>Number.isNaN(lineCooling(f)) && f.h2_cooling_share.every(Number.isNaN));
    }));
    assert(count>0); assert.deepEqual(errors,[]);
    console.log({count,largest});
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
