// node test/explorer_stages.cjs URL MANAGED_RUN
// Compare the history download to the accepted H₂ stages and all-attempt counters.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const [url, dir] = process.argv.slice(2);
function ledger(file) {
  const [header,...lines] = fs.readFileSync(path.join(dir,file),"utf8").split("\n");
  const names = header.split(",");
  return lines.filter(Boolean).map(line=>{
    const values = line.split(",");
    return Object.fromEntries(names.map((k,i)=>[k,values[i]]));
  });
}

(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror", e=>errors.push(String(e)));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const [download] = await Promise.all([page.waitForEvent("download"),page.click("#trackCSV")]);
    const [header,...records] = fs.readFileSync(await download.path(),"utf8").trim().split("\r\n");
    const names = JSON.parse("["+header+"]");
    const counters = ["h2_transfers","h2_reuses"];
    const fields = ["solves","held_erg_s","escaped_erg_s","relative","thermal"];
    const stageRows = ledger("h2_stages.csv");
    if (stageRows.length && Object.hasOwn(stageRows[0],"newton"))
      fields.push("newton","gmres","predictions","first_thermal","thermal_zone");
    const stages = ["midpoint","endpoint"];
    const keys = counters.concat(stages.flatMap(stage=>fields.map(k=>"h2_"+stage+"_"+k)));
    const solver = new Map(ledger("solver.csv").map(r=>[r.step,r]));
    const lines = new Map(stageRows.map(r=>[r.step+"_"+r.stage,r]));
    if (fields.includes("gmres") && new URL(url).searchParams.get("view")==="steps") {
      const rows = await page.evaluate(()=>{
        const {RUNS,ST} = window.__ex;
        return RUNS[ST.run].perf.map(r=>[r.step,r.gmres_h2,r.gmres_outside_h2]);
      });
      let checked = 0, outside = 0;
      for (const [k,inside,other] of rows) {
        const s = solver.get(String(k)), end = lines.get(k+"_endpoint");
        if (!end || !s || !Number.isFinite(inside)) continue;
        const sum = +end.gmres + (s.mode==="trbdf2" ? +lines.get(k+"_midpoint").gmres : 0);
        assert.equal(inside,sum);
        assert.equal(other,+s.gmres-sum);
        checked++;
        outside += other;
      }
      assert(checked>0 && await page.isVisible("#pf13") && await page.isVisible("#pf14"));
      console.log("Checked",checked,"steps with",outside,"GMRES iterations outside recorded stages");
    }
    assert(records.length>1);
    for (const line of records) {
      const cells = line.split(","), step = cells[names.indexOf("step")];
      const stats = solver.get(step);
      if (step!=="0") assert(stats);
      const expected = counters.map(k=>stats?.[k]);
      for (const stage of stages) {
        const row = lines.get(step+"_"+stage);
        assert.equal(!!row, !!stats && (stage==="endpoint" || stats.mode==="trbdf2"));
        expected.push(...fields.map(k=>row?.[k]));
      }
      keys.forEach((key,i)=>assert.equal(cells[names.indexOf(key)],
        expected[i]===undefined?"":String(Number(expected[i])), key+" at step "+step));
    }
    for (const key of keys) {
      await page.selectOption("#ty",key);
      assert.match(await page.textContent("#trh"),/H₂/);
      assert(await page.isVisible("#chemNote"));
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),key);
    }
    await page.selectOption("#ty","T_c");
    assert(!await page.isVisible("#chemNote"));
    assert.deepEqual(errors,[]);
    console.log("Verified",records.length,"frames and",keys.length,"H₂ histories on mobile");
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
