// node test/explorer_ir.cjs BASE_URL [red_run] [z19_run]
const {chromium} = require("playwright");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const [url,red="run49",cloud="run46"] = process.argv.slice(2);
const track = "ir_replay_evolved_over_replay";
(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    page.setDefaultTimeout(12000);
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    for (const [run,end,ratio] of [[red,88,52.76229508620351],[cloud,365,62.78005520768843]]) {
      const view = new URL(url);
      view.searchParams.set("run",run);
      view.searchParams.set("view","ir-replay");
      await page.goto(view.href);
      await page.waitForFunction(()=>window.__ready);
      assert.equal(await page.inputValue("#run"),run);
      assert.equal(await page.inputValue("#ty"),track);
      assert.equal(await page.inputValue("#tx"),"step");
      assert.equal(await page.inputValue("#frame"),String(end));
      if (run===cloud) {
        assert(await page.isVisible("#clockStop"));
        assert.match(await page.textContent("#clockStop"),/after step 365.*0\.000090725.*0\.0001 s/);
        assert.match(await page.textContent("#runReview"),/148% denser/);
      }
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      const signed = "ir_replay_excess_gap";
      await page.selectOption("#ty",signed);
      assert.equal(await page.inputValue("#ty"),signed);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      await page.selectOption("#ty","ir_replay_solver_excess");
      await page.selectOption("#ty","ir_replay_hd_over_bath");
      await page.tap("#irCompare");
      assert.equal(await page.inputValue("#ty"),track);
      const download = page.waitForEvent("download");
      await page.tap("#trackCSV");
      const lines = fs.readFileSync(await (await download).path(),"utf8").trim().replaceAll('"','').split(/\r?\n/);
      const header = lines.shift().split(",");
      const i = header.indexOf(track), j = header.indexOf("ir_replay_id");
      assert(i>0 && j>0);
      assert.equal(Number(lines[end].split(",")[i]),ratio);
      const gap = header.indexOf(signed);
      assert(gap>0);
      assert.equal(lines[0].split(",")[gap],"");
      assert.equal(Number(lines[end].split(",")[gap]),run===red ? 51.77445385276517 : 61.78834805599603);
      const digest = await page.evaluate(()=>window.__ex.RUNS[window.__ex.ST.run].source.ir_replay_id);
      assert.match(digest,/^[a-f0-9]{64}$/);
      for (const [k,line] of lines.entries()) {
        const row = line.split(","), covered = k>0 && k<=end;
        assert.equal(row[j],covered?"sha256_"+digest:"");
        assert.equal(row[i]!=="",covered);
      }
      console.log(run,end,ratio,lines.length,"frames");
    }
    assert.deepEqual(errors,[]);
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
