// node test/explorer_memory.cjs URL RUN_DIRECTORY
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const [url,dir] = process.argv.slice(2);
const keys = ["step_allocated_bytes","step_gc_s","process_peak_rss_bytes"];
const [head,...lines] = fs.readFileSync(dir+"/solver.csv","utf8").trim().split("\n");
const cols = head.split(",");
const expected = new Map(lines.map(line=>{
  const row = line.split(",");
  return [+row[0],keys.map(k=>Number(row[cols.indexOf(k)]))];
}));

(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812}});
    const errors = [];
    page.on("pageerror",e=>errors.push(e.message));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const [download] = await Promise.all([page.waitForEvent("download"),page.click("#stepsCSV")]);
    const [header,...rows] = fs.readFileSync(await download.path(),"utf8").trim().split("\r\n");
    const names = JSON.parse("["+header+"]");
    assert.equal(rows.length,expected.size);
    for (const line of rows) {
      const r = line.split(",");
      const step = +r[names.indexOf("step")];
      assert.deepEqual(keys.map(k=>Number(r[names.indexOf(k)])),expected.get(step));
    }
    const step = [...expected.keys()].at(-1);
    await page.locator("#costStep").fill(String(step));
    await page.locator("#costStep").press("Tab");
    const values = expected.get(step);
    for (let j=0;j<keys.length;j++) {
      const card = page.locator("#pv"+(17+j));
      assert(await card.isVisible());
      const text = await page.evaluate(x=>fmt(x),values[j]/[1e6,1,1e9][j]);
      assert.equal(await card.textContent(),"step "+step+" · "+text);
    }
    assert(await page.evaluate(()=>{
      const csv="step,t_s,time_lo_s,dt_s,wall_s\n1,20,0,1,2\n";
      const sample={time_s:20,time_lo_s:0,dt_s:1,step_gc_s:0,step_allocated_bytes:1,process_peak_rss_bytes:2};
      return [{time_s:21},{time_lo_s:1e-18},{dt_s:2},{step_gc_s:-1}].every(change=>
        !finite(parsePerf(csv,[],{},{1:{...sample,...change}})[0].step_gc_s));
    }));
    assert.deepEqual(errors,[]);
    console.log("Verified memory CSV, mobile readouts and mismatched samples",expected.size);
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
