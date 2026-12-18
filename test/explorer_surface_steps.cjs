// node test/explorer_surface_steps.cjs RUN100_URL surface.csv [STAGED_HTML]
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");

(async()=>{
  const [url,csv,html] = process.argv.slice(2);
  const target = new URL(url);
  target.searchParams.set("view","accretion-step");
  target.searchParams.set("step","1429");
  const budget = read(csv);
  assert.equal(budget.length,861);
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    if (html) await page.route(target.href,route=>route.fulfill({path:html,contentType:"text/html"}));
    await page.goto(target.href);
    await page.waitForFunction(()=>window.__ready);
    const label = ()=>page.textContent("#trv");
    const mode = ()=>page.inputValue("#ty");
    assert.equal(await mode(),"@accretion-step");
    assert.match(await label(),/step 1429 .*3\.14 → 4\.07 R☉\nNet inflow \+1\.54e-5 M☉\nFace change \+7\.00e-4 M☉ \(97\.85%\)/);
    assert(await page.isHidden("#fixedMassKey"));
    const fits = ()=>page.evaluate(()=>{
      const val=document.getElementById("trv");
      return document.documentElement.scrollWidth<=innerWidth && val.scrollHeight<=val.clientHeight+1;
    });
    assert(await fits());
    await page.tap("#surfacePrev");
    assert.match(await label(),/^step 1209 /);
    await page.tap("#surfaceNext");
    assert.match(await label(),/^step 1429 /);
    await page.tap("#surfaceMode");
    assert.equal(await mode(),"@accretion");
    assert.match(await label(),/step 1429 .*since step 576/);
    await page.tap("#surfaceMode");
    assert.equal(await mode(),"@accretion-step");
    await page.selectOption("#ty","M_surface");
    await page.tap("#surfaceInspect");
    assert.equal(await mode(),"@accretion-step");
    assert.match(await label(),/^step 1429 /);
    const table = new Map((await download(page,"#trackCSV")).map(row=>[row.step,row]));
    assert(Number.isNaN(table.get(576).surface_step_flow));
    let moved = 0;
    for (const row of budget) {
      const actual = table.get(row.step);
      assert.equal(actual.surface_step_flow,row.flow_solar);
      assert.equal(actual.surface_step_shift,row.selection_solar);
      assert.equal(actual.surface_step_growth,actual.M_surface-table.get(row.step-1).M_surface);
      assert.equal(actual.surface_flow_radius,row.surface_flow_radius);
      moved += Number(row.selection_solar!==0);
    }
    assert.equal(moved,14);
    await page.evaluate(()=>seek(RUNS[ST.run].frames.findIndex(fr=>fr.s.step===577)));
    assert.match(await label(),/Face change -/);
    assert.doesNotMatch(await label(),/%/);
    assert(await page.isDisabled("#surfacePrev"));
    await page.tap("#surfaceLast");
    assert(await page.isDisabled("#surfaceLast"));
    assert(await page.isDisabled("#surfaceNext"));
    assert(await fits());
    const chart=page.locator("#track");
    await chart.scrollIntoViewIfNeeded();
    const before=await chart.boundingBox();
    await page.mouse.move(before.x+before.width/2,before.y+before.height/2);
    assert.deepEqual(await chart.boundingBox(),before);
    await page.mouse.move(1,1);
    await page.evaluate(()=>refresh());
    assert.equal(await mode(),"@accretion-step");
    assert(await fits());
    await page.setViewportSize({width:1280,height:900});
    await page.waitForFunction(()=>document.querySelector("#track").clientWidth>400);
    assert(await fits());
    assert.deepEqual(errors,[]);
    console.log("Verified",budget.length,"steps and",moved,"surface changes");
  } finally {
    await browser.close();
  }
})().catch(e=>{console.error(e);process.exitCode=1});
