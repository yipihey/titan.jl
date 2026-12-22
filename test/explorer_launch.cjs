// node test/explorer_launch.cjs [local-viewer-url [run-id]]
const assert = require("node:assert/strict");
const {resolve} = require("node:path");
const {pathToFileURL} = require("node:url");
const {chromium} = require("playwright");
const [server, run] = process.argv.slice(2);

(async () => {
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812}});
    const errors = [], catalogs = [];
    page.on("pageerror", error => errors.push(error.message));
    page.on("request", request => {
      if (new URL(request.url()).pathname.endsWith("/runs.json")) catalogs.push(request.url());
    });
    await page.goto(pathToFileURL(resolve(__dirname,"../explorer/index.html")).href);
    assert.match(await page.innerText("body"), /bin\/titan explore path\/to\/run/);
    assert.doesNotMatch(await page.innerText("body"), /Failed to fetch|No runs.json/);
    assert.equal(catalogs.length, 0);
    assert(!await page.locator("#refreshbtn").isVisible());
    assert(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    if (server) {
      const url = new URL(server);
      if (run) url.searchParams.set("run",run);
      await page.goto(url.href);
      await page.waitForFunction(() => window.__ready && window.__ex.RUNS[window.__ex.ST.run]?.frames.length);
      assert(catalogs.length > 0);
      if (run) assert.equal(await page.inputValue("#run"), run);
      console.log(await page.evaluate(() => {
        const {ST, RUNS, MAN} = window.__ex;
        return {runs:MAN.runs.length,run:ST.run,step:RUNS[ST.run].frames.at(-1).s.step};
      }));
    }
    assert.deepEqual(errors,[]);
  } finally {
    await browser.close();
  }
})().catch(error => { console.error(error.message); process.exitCode = 1; });
