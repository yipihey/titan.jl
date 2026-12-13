// node test/explorer_conflict.cjs EXPLORER_URL?run=MANAGED_RUN
// Use a saved run with performance data so only the simulated updates intervene.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const url = process.argv[2], key = new URL(url).searchParams.get("run");

async function exercise(browser, file, changed) {
  const page = await browser.newPage();
  let manifests = 0, attempts = 0, version, repeat = false;
  const errors = [];
  page.on("pageerror",e=>errors.push(String(e)));
  await page.route("**/data/runs.json*",async route=>{
    const response = await route.fetch(), json = await response.json();
    const row = json.runs.find(r=>r.name===key);
    assert(row.provenance_id && row.perf && row.frames);
    version = row.version;
    manifests++;
    if (repeat || manifests===1) row.version = "superseded"+manifests;
    else if (changed) row[changed] = "different";
    await route.fulfill({response,json});
  });
  await page.route("**/data/"+key+"/*",async route=>{
    const target = new URL(route.request().url());
    if (target.pathname.endsWith("/"+file)) {
      attempts++;
      if (repeat || attempts===1) return route.fulfill({status:409});
    }
    // Simulate successful reads up to the point where the writer publishes.
    target.searchParams.set("v",version);
    return route.continue({url:target.href});
  });
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready);
  const state = ()=>page.evaluate(()=>{
    const {ST,RUNS,MAN} = window.__ex, r = RUNS[ST.run];
    return {count:r.frames.length,v:r.v,err:r.err,listed:MAN.runs.find(e=>e.name===ST.run).version};
  });
  const result = await state();
  assert.equal(manifests,2);
  if (changed) {
    assert.equal(attempts,1);
    assert.match(result.err,/HTTP 409/);
    assert.equal(result.count,0);
  } else {
    assert.equal(attempts,2);
    assert(!result.err && result.count>0);
    assert.equal(result.v,version);
    assert.equal(result.listed,version);
    if (file==="frames.json") {
      repeat = true;
      await page.evaluate(()=>window.__ex.refresh());
      const cached = await state();
      assert.equal(attempts,4);
      assert.equal(manifests,4);
      assert.match(cached.err,/HTTP 409/);
      assert.equal(cached.v,result.v);
      assert.equal(cached.count,result.count);
    }
  }
  assert.deepEqual(errors,[]);
  await page.close();
  console.log(file,changed||"recovered",attempts);
}
(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    for (const file of ["frames.json","frames.f32","perf.csv"]) await exercise(browser,file);
    for (const change of ["provenance_id","source_id","heat_replay_id","radiation_replay_id","tracer_replay_id"])
      await exercise(browser,"frames.json",change);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
