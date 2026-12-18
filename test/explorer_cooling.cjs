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
    const budget = Object.hasOwn(reference[0],"returned");
    if (budget) {
      assert.equal(await page.inputValue("#frame"),String(new Set(reference.map(r=>r.step)).size-1));
      assert(await page.isVisible("#lineBudget"));
      for (const key of ["h2_gas_loss_erg_s","h2_half_radius","h2_profile_gap_erg_s"]) {
        await page.selectOption("#ty",key,{timeout:3000});
        assert.match(await page.textContent("#chemNote"),/signed continuum return/);
      }
    }
    const height = budget ? await page.locator("#lineBudget").evaluate(e=>e.offsetHeight) : null;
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
      if (budget) {
        // Signed differences can be tiny. Sum the absolute volume-error
        // bounds, with one rounding per term, before testing each total.
        const sum = f=>ref.reduce((a,r)=>a+f(r),0);
        const error = f=>ref.reduce((s,r,i)=>s+Math.abs(f(r))*
          (bounds[i]+ref.length*Number.EPSILON),0);
        const gas = r=>r.power, back = r=>r.returned;
        for (const [i,r] of ref.entries())
          assert(Math.abs(profile[i].h2_shell_return-r.returned)<=Math.abs(r.returned)*bounds[i]);
        for (const [field,f] of [["cooling",r=>Math.max(0,gas(r))],
                                ["heating",r=>Math.max(0,-gas(r))],["return",back],["gas_loss",gas]]) {
          assert(Math.abs(h["h2_"+field+"_erg_s"]-sum(f))<=error(f));
        }
        assert(Math.abs(h.h2_before_return_erg_s-(sum(gas)+sum(back)))<=error(gas)+error(back));
        assert.equal(h.h2_escape,ref[0].escape);
        assert.equal(h.h2_profile_gap_erg_s,h.h2_gas_loss_erg_s-h.h2_escape);
        let cumulative = 0;
        const half = ref.findIndex(r=>(cumulative+=Math.max(0,r.power))>=total/2);
        assert.equal(h.h2_half_zone,half+1);
        const radius = ref[half].outer_cm/6.957e10;
        assert(Math.abs(h.h2_half_radius/radius-1)<=Math.expm1(Math.abs(Math.log(radius))*2**-24)+4*Number.EPSILON);
        const expected = [h.h2_cooling_erg_s,h.h2_heating_erg_s,h.h2_before_return_erg_s,h.h2_return_erg_s,
          h.h2_gas_loss_erg_s,h.h2_escape,h.h2_profile_gap_erg_s].map(n=>n/3.828e33);
        assert.deepEqual(await page.locator("#lineValues b").allTextContents(),
          [...expected.map(x=>x===0?"0":x.toPrecision(5)),await page.evaluate(x=>fmt(x),h.h2_half_radius)]);
        assert.match(await page.textContent("#lineProbe"),new RegExp("· "+h.h2_half_zone+"$"));
        assert.equal(await page.locator("#lineBudget").evaluate(e=>e.offsetHeight),height);
        await page.tap("#lineProbe",{timeout:3000});
        assert.equal(+(await page.inputValue("#zone")),half+1);
        assert.equal(await page.inputValue("#field"),"h2_cooling_share");
      }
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
    if (budget) assert(await page.evaluate(()=>{
      function test(loss,absorbed) {
        const f = {logr_o:[0,1],h2_line_net:loss,h2_absorbed:absorbed};
        const s = {h2_escape:0};
        lineCooling(f,s);
        return s;
      }
      const a = test([0,-1],[0,-2]), b = test([1,0],[NaN,1]), c = test([NaN,1],[1,1]);
      return a.h2_return_erg_s<0 && a.h2_heating_erg_s>0 && a.h2_cooling_erg_s===0 &&
        Number.isNaN(a.h2_half_zone) && Number.isNaN(a.h2_half_radius) &&
        b.h2_half_zone===1 && Number.isNaN(b.h2_before_return_erg_s) && b.h2_gas_loss_erg_s>0 &&
        Number.isNaN(c.h2_profile_gap_erg_s) && Number.isNaN(c.h2_half_zone) && c.h2_return_erg_s>0;
    }));
    console.log({count,largest});
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
