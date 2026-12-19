// Check a short, densely saved TR-BDF2 run, including discarded estimates.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const [url,table] = process.argv.slice(2);

function rows(s) {
  const [head,...data] = s.trim().replaceAll('"',"").split(/\r?\n/);
  const keys = head.split(",");
  return data.map(r=>Object.fromEntries(r.split(",").map((v,i)=>[keys[i],v])));
}

(async()=>{
  const expected = rows(fs.readFileSync(table,"utf8"));
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812}});
    const errors = [];
    page.on("pageerror",e=>errors.push(e.message));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const [download] = await Promise.all([page.waitForEvent("download"),page.click("#curvatureCSV")]);
    const actual = rows(fs.readFileSync(await download.path(),"utf8"));
    assert.equal(actual.length,expected.length);
    for (const [i,r] of expected.entries()) {
      for (const [k,v] of Object.entries(r)) {
        if (k==="family") assert.equal(actual[i][k],v);
        else assert.equal(Number(actual[i][k]),k==="accepted" ? Number(v==="true") : Number(v),k);
      }
      if (r.accepted!=="true") continue;
      await page.locator("#costStep").fill(r.step);
      await page.locator("#costStep").press("Tab");
      const text = await page.textContent("#pv7");
      assert(text.includes("step "+r.step) && text.includes(String(Number(r.value))),text);
      const where = ["u","w"].includes(r.family) ? "face" : "shell";
      assert(text.includes(where+" "+r.k),text);
      if (r.family==="x" && r.component==="2") assert(text.includes("H₂"),text);
    }
    assert.deepEqual(errors,[]);
    console.log("Verified",actual.length,"curvature checks at mobile width");
  } finally {
    await browser.close();
  }
})().catch(e=>{ console.error(e); process.exitCode=1; });
