// node test/explorer_exact_time.cjs URL?run=run32 run33 266 235
// Use two saved steps at the same elapsed time. Neighboring steps may differ.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const [url, other, target, expected] = process.argv.slice(2);

async function verify(browser, touch) {
  const page = await browser.newPage({viewport:{width:touch?375:1280,height:812},isMobile:touch,hasTouch:touch});
  const errors = [];
  page.on("pageerror",e=>errors.push(e.message));
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready);
  await page.selectOption("#ovr",other);
  await page.waitForFunction(([k,step])=>window.__ex.RUNS[k]?.frames.some(f=>f.s.step===step),[other,+expected]);
  await page.selectOption("#mtch","time_s");
  const time = await page.evaluate(step=>{
    const {RUNS,ST,seek} = window.__ex;
    const i = RUNS[ST.run].frames.findIndex(f=>f.s.step===step);
    seek(i);
    return RUNS[ST.run].frames[i].s.time_s;
  },+target);
  assert(Number.isFinite(time));
  const label = ()=>page.textContent("#key");
  assert((await label()).includes(other+" at step "+expected+" (exact elapsed time "+time+" s)"));
  assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
  // Touch only the copy in the browser. Keep the rounded years unchanged.
  for (const replacement of [time + Math.max(1,Math.abs(time))*Number.EPSILON,null]) {
    await page.evaluate(([k,step,t])=>{
      const {RUNS,drawAll} = window.__ex;
      RUNS[k].frames.find(f=>f.s.step===step).s.time_s=t;
      drawAll();
    },[other,+expected,replacement]);
    assert((await label()).includes(other+": no identical saved time in seconds"));
  }
  await page.selectOption("#mtch","time");
  assert((await label()).includes(other+" at step "));
  assert.deepEqual(errors,[]);
  await page.close();
}

(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    for (const touch of [false,true]) await verify(browser,touch);
  } finally { await browser.close(); }
})();
