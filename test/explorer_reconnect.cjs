// TITAN_VIEWER_URL points to a live Explorer. Pass a run with at least two frames.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");

(async () => {
  const url = new URL(process.env.TITAN_VIEWER_URL);
  const run = process.argv[2];
  url.searchParams.set("run", run);
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page = await browser.newPage({viewport:{width:390,height:840}, isMobile:true});
    const errors = [];
    page.on("pageerror", e => errors.push(e.message));
    let requests = 0, failures = 2;
    await page.route("**/runs.json?*", route => {
      requests++;
      if (failures) { failures--; return route.abort("connectionreset") }
      return route.continue();
    });
    await page.goto(url.href);
    await page.waitForFunction(() => document.getElementById("livestamp").textContent.includes("Retrying"));
    assert.equal(requests, 2);
    await page.evaluate(() => window.dispatchEvent(new Event("online")));
    await page.waitForFunction(() => window.__ready);
    const selection = () => page.evaluate(() => {
      const {ST,RUNS} = window.__ex;
      return [ST.run,ST.i,RUNS[ST.run].frames[ST.i].s.step];
    });
    await page.evaluate(() => window.__ex.seek(0));
    const initial = await selection();
    assert.equal(initial[0],run);
    const before = requests;
    failures = 1;
    await page.evaluate(() => window.__ex.refresh());
    assert.equal(requests,before+2);
    assert.deepEqual(await selection(),initial);
    failures = 2;
    await page.evaluate(() => window.__ex.refresh());
    assert.match(await page.innerText("#warning"),/Showing cached data/);
    assert.deepEqual(await selection(),initial);
    await page.evaluate(() => document.dispatchEvent(new Event("visibilitychange")));
    await page.waitForFunction(() => !document.getElementById("warning").textContent.includes("Showing cached data"));
    assert.deepEqual(await selection(),initial);
    assert.deepEqual(errors,[]);
    console.log("Recovered startup and refresh with selection intact", initial);
  } finally { await browser.close() }
})().catch(e => { console.error(e.name, e.message.split("\n")[0].replace(/https?:\/\/\S+/g,"[viewer]")); process.exitCode=1 });
