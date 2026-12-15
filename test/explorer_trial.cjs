// Compare a phone-size replay and its exports with the trial ledgers.
const assert=require("node:assert/strict");
const {chromium}=require("playwright");
const {read,download}=require("./explorer_numeric_csv.cjs");
const [url,trial]=process.argv.slice(2);
(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const steps=read(trial+"/sequence.csv"), ions=read(trial+"/ions.csv");
    assert.equal(await page.inputValue("#ty"),"centre_xHep");
    assert.equal(await page.inputValue("#tx"),"recent_s");
    assert.match(await page.textContent("#runReview"),/Diagnostic restart/);
    assert.match(await page.textContent("#chemNote"),/helium/);
    const other=new URL(url).searchParams.get("compare");
    if (other) {
      assert.equal(await page.inputValue("#ovr"),other);
      assert.equal(await page.inputValue("#mtch"),"time_s");
      const clocks=await page.evaluate(other=>{
        const {RUNS,ST}=window.__ex;
        return [ST.run,other].map(name=>{
          const frames=RUNS[name].frames;
          return [frames[0],frames.at(-1)].map(({s})=>[s.time_s,s.time_lo_s]);
        });
      },other);
      assert.deepEqual(clocks[0],clocks[1]);
    }
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    const csv=await download(page,"#trackCSV");
    const radiation=read(trial+"/radiation.csv");
    assert.equal(csv.length,steps.length+1);
    assert.equal(csv.at(-1).recent_s,0);
    assert(Number.isNaN(csv[0].gmres));
    for (const [i,r] of steps.entries()) {
      const f=csv[i+1],h=ions[i];
      assert.equal(h.step,r.step);
      for (const [a,b] of [["step","step"],["time_s","time_s"],["time_lo_s","time_lo_s"],
                            ["dt_s","dt_s"],["gmres","gmres"],["newton","accepted_newton"],
                            ["T_c","centre_K"],["imbalance","imbalance"],["h2_escaped_erg","escaped_erg"]]) {
        assert.equal(f[a],r[b],a+" at "+r.step);
      }
      assert.equal(f.centre_xHep,h.Heplus);
      assert.equal(f.centre_xHepp,h.Hepp);
      assert.equal(f.radiation_absolute_erg,radiation[i].absolute_erg);
      assert(csv[i].recent_s<f.recent_s);
    }
    await page.selectOption("#ty","centre_xHepp");
    for (const i of [1,steps.length]) {
      await page.evaluate(i=>window.__ex.seek(i),i);
      const profile=await download(page,"#profileCSV");
      assert.equal(profile.length,100);
      assert.equal(profile[0].xHep,Math.fround(ions[i-1].Heplus));
      assert.equal(profile[0].xHepp,Math.fround(ions[i-1].Hepp));
      assert.equal(profile[0].xH2,Math.fround(steps[i-1].centre_xH2));
    }
    assert.deepEqual(errors,[]);
    console.log("Verified",csv.length,"frames and two radial exports through",steps.at(-1).step);
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
