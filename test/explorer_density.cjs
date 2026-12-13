// node test/explorer_density.cjs FIRST_LAW_URL PILOT_RUN_ID
// Use the 100-shell runs with profiles at every step through 239 and 284.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");

(async()=>{
  const [url, other] = process.argv.slice(2);
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready && document.querySelector("#pc0")._profile);
    await page.selectOption("#ovr",other);
    await page.waitForFunction(k=>window.__ex.RUNS[k]?.frames.length>284,other);
    await page.selectOption("#mtch","peak_rho");
    await page.selectOption("#ty","T_c");
    await page.selectOption("#tx","peak_rho");
    const result = await page.evaluate(k=>{
      const {RUNS,ST,seek} = window.__ex;
      seek(239);
      const logPeak = f=>Math.max(...f.f.logrho);
      const frames = RUNS[ST.run].frames, xs = document.querySelector("#track")._map.xs;
      const target = logPeak(frames[239]);
      const differences = RUNS[k].frames.map(f=>Math.abs(logPeak(f)-target));
      return {
        maxError:Math.max(...frames.map((f,i)=>Math.abs(logPeak(f)-xs[i]))),
        match:differences.indexOf(Math.min(...differences)),
        delta:logPeak(RUNS[k].frames[284])-target,
        width:document.documentElement.scrollWidth
      };
    },other);
    assert(result.maxError < 1e-12,JSON.stringify(result));
    assert.equal(result.match,284);
    assert(result.width<=375);
    assert(await page.isVisible("#peakNote"));
    assert(await page.isVisible("#matchPeakNote"));
    assert((await page.textContent("#key")).includes(other+" at step 284 (offset "+result.delta.toPrecision(3)+" dex)"));
    assert.match(await page.textContent("#trv"),/ρ peak .* g cm⁻³ .*step 239/);
    const track = page.locator("#track");
    const position = await track.evaluate(c=>({x:c._map.A.X(c._map.xs[239]),y:55}));
    await page.evaluate(()=>window.__ex.seek(0));
    await track.tap({position});
    assert.equal(await page.evaluate(()=>window.__ex.ST.i),239);
    // Perturb only the in-memory overlay to test unavailable, repeated
    // and out-of-range peaks without writing to either run.
    const labels = await page.evaluate(k=>{
      const {RUNS,ST,drawAll} = window.__ex;
      const frames = RUNS[k].frames;
      const peak = RUNS[ST.run].frames[ST.i].s.peak_rho;
      function label() {drawAll();return document.querySelector("#key").textContent;}
      for (const f of frames) f.s.peak_rho = NaN;
      const missing = label();
      frames[3].s.peak_rho = frames[7].s.peak_rho = peak/10;
      const outside = label();
      frames[8].s.peak_rho = peak*2;
      frames[9].s.peak_rho = peak*.45;
      return {missing,outside,log:label()};
    },other);
    assert.match(labels.missing,/no frame at this stage/);
    assert.match(labels.outside,/at step 3 .*outside saved range/);
    assert.match(labels.log,/at step 8 .*0.301 dex\)/);
    assert.deepEqual(errors,[]);
    console.log("Peak-density matching, gaps, log distance, range, mobile track and tap passed",result);
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
