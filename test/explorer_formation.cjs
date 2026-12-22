// Replay Run 106 on a phone viewport against independent checkpoint values.
// Optional third argument replaces just the served page in this test browser.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const [url,history,html] = process.argv.slice(2);
const [, ...rows] = fs.readFileSync(history,"utf8").trim().split("\n");
(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    if (html) await page.route(url,route=>route.fulfill({path:html,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    for (const line of rows) {
      const [step,,,,,,rate,,formed] = line.split(",").map(Number);
      const value = await page.evaluate(step=>{
        const {RUNS,ST,seek} = window.__ex;
        const i = RUNS[ST.run].frames.findIndex(f=>f.s.step===step);
        if (i<0) throw new Error("Missing step "+step);
        seek(i);
        return RUNS[ST.run].frames[i].s.centre_growth_ff;
      },step);
      assert(Math.abs(value-rate)<1e-12,step+" growth "+value+" vs "+rate);
      const chips = await page.textContent("#chips");
      assert(chips.includes("Protostar criterion"+(formed?"met":"unmet")));
      assert(chips.includes("Centre · Δln ρ per free-fall time"+rate.toPrecision(3)));
    }
    assert.deepEqual(errors,[]);
    console.log(rows.length+" collapse frames verified");
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
