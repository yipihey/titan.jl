// Check a short, densely saved TR-BDF2 run, including discarded estimates.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
// Optionally compare a verified prefix of a longer run with the
// full-precision grid locations from check_front_history.py.
const [url,table,attempts] = process.argv.slice(2);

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
    const locations = attempts && rows(fs.readFileSync(attempts,"utf8"));
    const actual = rows(fs.readFileSync(await download.path(),"utf8"))
      .filter(r=>!locations || Number(r.step)<=Number(expected.at(-1).step));
    assert.equal(actual.length,expected.length);
    if (locations) assert.equal(locations.length,expected.length);
    const visited = new Set();
    for (const [i,r] of expected.entries()) {
      for (const [k,v] of Object.entries(r)) {
        if (k==="family") assert.equal(actual[i][k],v);
        else assert.equal(Number(actual[i][k]),k==="accepted" ? Number(v==="true") : Number(v),k);
      }
      if (locations) {
        assert.equal(r.step,locations[i].step);
        assert.equal(r.check,locations[i].attempt);
        assert.equal(actual[i].start_shock_shell,locations[i].shock_start);
        assert.equal(actual[i].shell_minus_start_shock_shell,locations[i].shell_minus_shock_start);
      }
      if (r.accepted!=="true") continue;
      const key = [r.family,r.component,r.k].join("/");
      if (locations && visited.has(key)) continue;
      visited.add(key);
      await page.locator("#costStep").fill(r.step);
      await page.locator("#costStep").press("Tab");
      const text = await page.textContent("#pv7");
      assert(text.includes("step "+r.step) && text.includes(String(Number(r.value))),text);
      const where = ["u","w"].includes(r.family) ? "face" : "shell";
      assert(text.includes(where+" "+r.k),text);
      if (r.family==="x" && r.component==="2") assert(text.includes("H₂"),text);
      if (locations) {
        const offset = locations[i].shell_minus_shock_start;
        if (offset==="1") assert(text.includes("outside shock at start"),text);
        if (offset==="0") assert(text.includes("inside shock at start"),text);
        if (r.family==="x" && r.component==="1") assert(text.includes("H⁺"),text);
      }
    }
    const probes = await page.evaluate(()=>{
      const a={s:{step:1,time_s:2,R_accretion_shock:10},n:3,f:{logr_o:[0,1,2]}};
      const b={s:{step:2,time_s:3,dt_s:1},n:3,f:{logr_o:[0,1,2]}};
      const test=(x,y)=>startingShock(x,y)??null;
      const changed={logr_o:[0,1,3]}, ambiguous={logr_o:[0,1,1]};
      return [test(a,b),test(null,b),test(a,{...b,f:changed}),
        test({...a,f:ambiguous},{...b,f:ambiguous}),
        test(a,{...b,s:{...b.s,step:3}}),test(a,{...b,s:{...b.s,dt_s:2}})];
    });
    assert.deepEqual(probes,[2,null,null,null,null,null]);
    assert.deepEqual(errors,[]);
    console.log("Verified",actual.length,"curvature checks at mobile width");
  } finally {
    await browser.close();
  }
})().catch(e=>{ console.error(e); process.exitCode=1; });
