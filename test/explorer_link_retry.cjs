// Force an interrupted first load and recover the selected history exactly once.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const [url,html] = process.argv.slice(2);
const query = new URL(url).searchParams;
const key = query.get("run"), step = Number(query.get("step"));
assert(key && step>0 && query.get("view")==="core-flow");
(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(String(e)));
    if (html) await page.route(url,route=>route.fulfill({path:html,contentType:"text/html"}));
    let fail=true, conflicts=0;
    await page.route("**/data/"+key+"/frames.json*",route=>{
      if (!fail) return route.continue();
      conflicts++;
      return route.fulfill({status:409});
    });
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const state=()=>page.evaluate(()=>{
      const {RUNS,ST}=window.__ex, r=RUNS[ST.run];
      return {err:r.err,n:r.frames.length,step:r.frames[ST.i]?.s.step,track:document.querySelector("#ty").value};
    });
    const empty=await state();
    assert.match(empty.err,/HTTP 409/);
    assert.equal(empty.n,0);
    assert(conflicts>0);
    fail=false;
    await page.evaluate(()=>window.__ex.refresh());
    const result=await state();
    assert(!result.err && result.n>0,JSON.stringify(result));
    assert.equal(result.track,"core_growth_ff");
    assert.equal(result.step,step);
    await page.selectOption("#ty","T_c");
    await page.evaluate(()=>{window.__ex.seek(5);return window.__ex.refresh()});
    const later=await state();
    assert.equal(later.track,"T_c");
    assert.notEqual(later.step,step);
    // The same name can be rebound to a different run. Never seek the
    // old link after recovery if the input identity changed.
    fail=true;
    await page.route("**/data/runs.json*",async route=>{
      const response=await route.fetch(), json=await response.json();
      if (fail) json.runs.find(r=>r.name===key).provenance_id="different";
      await route.fulfill({response,json});
    });
    await page.reload();
    await page.waitForFunction(()=>window.__ready);
    assert.equal((await state()).n,0);
    fail=false;
    await page.evaluate(()=>window.__ex.refresh());
    const rebound=await state();
    assert(!rebound.err && rebound.n>0,JSON.stringify(rebound));
    assert.notEqual(rebound.track,"core_growth_ff");
    assert.notEqual(rebound.step,step);
    assert.deepEqual(errors,[]);
    console.log("Recovered linked history after conflict",result);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
