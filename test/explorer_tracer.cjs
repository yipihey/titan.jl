// node test/explorer_tracer.cjs EXPLORER_URL balance.csv [central_h2.csv for an attached replay]
const assert = require("node:assert/strict");
const fs = require("node:fs");
const crypto = require("node:crypto");
const {chromium} = require("playwright");
const {read} = require("./explorer_numeric_csv.cjs");
const [url,file,stages] = process.argv.slice(2);
const records = read(file);
const sha = stages && crypto.createHash("sha256").update(fs.readFileSync(stages)).digest("hex");
const fields = Object.keys(records[0]).filter(k=>!["time_s","dt_s","step"].includes(k));
assert.equal(fields.length,14);
async function check(browser,width) {
  const phone = width===375;
  const page = await browser.newPage({viewport:{width,height:812},isMobile:phone,hasTouch:phone});
  const errors = [];
  page.on("pageerror",err=>errors.push(String(err)));
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready);
  assert(await page.isVisible("#tracerBudget"));
  const label = await page.textContent("#tracerIdentity");
  assert(sha ? label.endsWith(sha) : label.includes("Recorded by the solver"));
  assert.equal(await page.locator("#tracerStep option").count(),records.length+1);
  for (const r of records) {
    await page.selectOption("#tracerStep",{label:String(r.step)});
    assert.equal(await page.evaluate(()=>{
      const {ST,RUNS} = window.__ex;
      return RUNS[ST.run].frames[ST.i].s.step;
    }),r.step);
    const text = await page.locator("#tracerValues b").allTextContents();
    const keys = ["initial","final","delta","advection","mixing","chemistry","closure"];
    assert.equal(text.length,keys.length);
    for (const [i,k] of keys.entries()) {
      const ref = r[k+"_x"];
      // Three significant figures in the compact chips.
      assert(Math.abs(Number(text[i])-ref)<=0.005*Math.abs(ref),[k,text[i],ref].join(" "));
    }
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
  }
  const [download] = await Promise.all([page.waitForEvent("download"),page.click("#trackCSV")]);
  const path = await download.path();
  const lines = fs.readFileSync(path,"utf8").trimEnd().split(/\r?\n/);
  const id = lines.shift().split(",").indexOf('"central_h2_replay_id"');
  assert.equal(id>=0,!!sha);
  const saved = read(path);
  const lookup = new Map(records.map(r=>[r.step,r]));
  for (const [i,row] of saved.entries()) {
    const r = lookup.get(row.step);
    if (sha) assert.equal(lines[i].split(",")[id],r ? '"sha256_'+sha+'"' : "");
    for (const k of fields) assert.equal(row["tracer_"+k],r ? r[k] : NaN,k);
    lookup.delete(row.step);
  }
  assert.equal(lookup.size,0);
  assert.deepEqual(errors,[]);
  console.log({width,frames:saved.length,steps:records.length,fields:fields.length});
  await page.close();
}
(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {for(const width of [375,1280]) await check(browser,width);}
  finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
