// Exercise a packed cloud timeline at phone width. Pass a loopback URL and frames.json.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const [url,file] = process.argv.slice(2);
const meta = JSON.parse(fs.readFileSync(file,"utf8"));

async function download(page,id) {
  const [data] = await Promise.all([page.waitForEvent("download"),page.click("#"+id)]);
  const [header,...lines] = fs.readFileSync(await data.path(),"utf8").trim()
    .replaceAll('"',"").split(/\r?\n/).map(line=>line.split(","));
  return lines.map(line=>{
    assert.equal(header.length,line.length);
    return Object.fromEntries(header.map((k,i)=>[k,line[i]]));
  });
}

(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812}});
    const errors = [];
    page.on("pageerror",e=>errors.push(e.message));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready,null,{timeout:60000});
    const picker = page.locator("#lineage");
    assert(await picker.isVisible());
    assert.deepEqual(await picker.locator("option").evaluateAll(a=>a.map(x=>Number(x.value))),
      meta.lineage.map(x=>x.first));
    const revisions = await download(page,"lineageCSV");
    assert.equal(revisions.length,meta.lineage.length);
    for (const [i,x] of meta.lineage.entries()) {
      const row = revisions[i];
      assert.equal(row.solver_revision,"git_"+x.commit);
      assert.equal(Number(row.first_step),x.first);
      assert.equal(Number(row.last_step),x.last);
      assert.equal(row.prefix_sha256,"sha256_"+x.prefix);
      assert.equal(row.parent_checkpoint_sha256,i ? "sha256_"+x.parent_checkpoint : "");
      assert.equal(Number(row.compensated_atomic_lines),Number(x.compensated_atomic_lines));
      await picker.selectOption(String(x.first));
      assert.equal(Number(await page.inputValue("#frame")),x.first);
      assert((await page.textContent("#origin")).includes(x.commit));
      await page.locator("#frame").evaluate((el,last)=>{
        el.value=last;
        el.dispatchEvent(new Event("input"));
      },x.last);
      assert.equal(Number(await picker.inputValue()),x.first);
      assert((await page.textContent("#origin")).includes(x.provenance_id));
      if (i+1<meta.lineage.length) {
        await page.locator("#frame").press("ArrowRight");
        assert.equal(Number(await picker.inputValue()),x.last+1);
      }
    }
    const profile = await download(page,"profileCSV");
    assert.equal(profile.length,meta.frames.at(-1).n);
    assert(profile.every(row=>row.solver_revision==="git_"+meta.lineage.at(-1).commit));
    const track = await download(page,"trackCSV");
    assert.equal(track.length,meta.frames.length);
    for (const [step,row] of track.entries()) {
      assert.equal(Number(row.step),step);
      const segment=meta.lineage.find(x=>step<=x.last);
      assert.equal(row.solver_revision,"git_"+segment.commit);
      assert.equal(row.segment_provenance_sha256,"sha256_"+segment.provenance_id);
      for (const key of ["time_s","time_lo_s","T_c","cumulative_imbalance_erg"]) {
        const value=meta.frames[step].s[meta.scalars.indexOf(key)];
        assert.equal(row[key]==="" ? null : Number(row[key]),value,key);
      }
    }
    assert.deepEqual(errors,[]);
    console.log("Verified",revisions.length,"revisions and",track.length,"steps at mobile width");
  } finally {
    await browser.close();
  }
})().catch(e=>{console.error(e);process.exitCode=1;});
