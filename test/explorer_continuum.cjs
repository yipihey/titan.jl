// node test/explorer_continuum.cjs EXPLORER_URL radiation_budget.csv
// Select a contiguous, every-step run in the URL. Frame zero may be a handoff.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const [url,file] = process.argv.slice(2);
function csv(path) {
  const [header,...rows] = fs.readFileSync(path,"utf8").trim().split(/\r?\n/);
  const keys = header.replaceAll('"',"").split(",");
  return rows.map(line=>Object.fromEntries(line.split(",").map((v,i)=>[keys[i],v])));
}
const records = csv(file);
const config = fs.readFileSync(path.join(path.dirname(file),"config.toml"),"utf8");
const edges = JSON.parse(config.match(/^edges_ev = (.*)$/m)[1]);
const band = g => (edges[g-2] ?? 0)+"–"+(edges[g-1] ?? "∞")+" eV";
function peakStep(key) {
  const value = r=>r[key]==="Inf" ? Infinity : Number(r[key]);
  const peak=records.reduce((a,b)=>value(b)>value(a) ? b : a);
  return String(records.indexOf(peak)+1);
}
async function check(browser, mobile) {
  const page = await browser.newPage({viewport:{width:mobile?375:1280,height:812},isMobile:mobile,hasTouch:mobile});
  const errors = [];
  page.on("pageerror",e=>errors.push(String(e)));
  const link = new URL(url);
  link.searchParams.set("view","continuum");
  await page.goto(link.href);
  await page.waitForFunction(()=>window.__ready);
  assert.equal(await page.inputValue("#frame"),peakStep("relative"));
  assert.equal(await page.inputValue("#ty"),"radiation_relative");
  assert.equal(await page.inputValue("#tx"),"step");
  await page.evaluate(()=>window.__ex.seek(0));
  assert(await page.isVisible("#continuumBudget"));
  assert.match(await page.textContent("#continuumNote"),/No accepted/);
  assert(await page.isDisabled("#continuumProbe"));
  assert.deepEqual(await page.evaluate(()=>{
    const R = RUNS[ST.run], e = R.source.radiation_edges_ev;
    const same = radiation_edges_ev => sameBands(R,{...R,source:{...R.source,radiation_edges_ev}});
    return [e,same(e.slice()),same(e.map((v,i)=>i?v:v+1e-10)),same(undefined)];
  }),[edges,true,false,false]);
  const legend = await page.textContent("#mgkey");
  for (let g=1;g<=edges.length+1;g++) assert(legend.includes(band(g)),legend);
  assert.deepEqual(await page.evaluate(()=>{
    const test = (k,g)=>!!peakRadiationSample({n:2,s:{radiation_shell:k,radiation_group:g},
      f:{logE_2:[NaN,0]}});
    return [test(0,2),test(1,2),test(2,2),test(2,3),test(3,2),test(1.5,2)];
  }),[false,false,true,false,false,false]);
  const height=()=>page.locator("#continuumBudget").evaluate(el=>el.getBoundingClientRect().height);
  const firstHeight=await height();
  for (const key of ["relative","absolute_erg"]) {
    await page.selectOption("#continuumJump",key);
    assert.equal(await page.inputValue("#frame"),peakStep(key));
    assert.equal(await page.inputValue("#continuumJump"),"");
    assert.match(await page.textContent("#continuumNote"),/can cancel/);
    assert.equal(await height(),firstHeight);
  }
  assert.deepEqual(await page.evaluate(()=>{
    const frames = [null,3,3,null].map(radiation_relative=>({s:{radiation_relative}}));
    const results = [continuumPeak(frames,"relative"),continuumPeak(frames,"absolute_erg")];
    Object.assign(frames[3].s,{radiation_energy_erg:0,radiation_gross_erg:1});
    return [...results,continuumPeak(frames,"relative")];
  }),[1,-1,3]);
  await page.evaluate(()=>window.__ex.seek(0));
  for (const name of ["radiation_relative","radiation_group","radiation_centre_group1_erg"]) {
    await page.selectOption("#ty",name,{timeout:3000});
    assert.match(await page.textContent("#chemNote"),/unweighted energy residuals/);
    assert(await page.isVisible("#chemNote"));
  }
  const [download] = await Promise.all([page.waitForEvent("download"),page.click("#trackCSV")]);
  const rows = csv(await download.path());
  assert.equal(rows.length, records.length+1);
  assert.equal(rows[0].radiation_relative,"");
  let checked = 0;
  for (const [i,expected] of records.entries()) {
    const row = rows[i+1];
    assert.equal(Number(row.step),Number(expected.step));
    for (const key of Object.keys(expected)) {
      if (key==="step" || key==="dt_s") continue;
      const value=Number(expected[key]), d=row["radiation_"+key];
      if (!Number.isFinite(value)) assert.equal(d,"");
      else {assert(d!==""); assert.equal(Number(d),value);}
      ++checked;
    }
    await page.evaluate(k=>window.__ex.seek(k),i+1);
    assert.equal(await height(),firstHeight);
    const values = await page.locator("#continuumValues b").allTextContents();
    assert.equal(values[1],expected.shell+" / "+expected.group);
    assert.equal(values.at(-1),band(Number(expected.group)));
    assert.equal(values[0],await page.evaluate(x=>fmt(x),Number(expected.relative)));
    assert.equal(values[4],await page.evaluate(x=>fmt(x),Number(expected.centre_group1_erg)));
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
  }
  assert(checked>0);
  const peak = peakStep("relative"), row = records[Number(peak)-1];
  await page.evaluate(i=>window.__ex.seek(i),Number(peak));
  const field = "logE_"+row.group;
  const expected = await page.evaluate(([field,k])=>
    RUNS[ST.run].frames[ST.i].f[field]?.[k-1],[field,+row.shell]);
  if (Number.isFinite(expected)) {
    await page.click("#continuumProbe");
    assert.equal(await page.inputValue("#zone"),row.shell);
    assert.equal(await page.inputValue("#field"),field);
    assert.equal(await page.textContent("#sample"),expected.toPrecision(9));
    assert.equal(await page.inputValue("#frame"),peak);
  } else assert(await page.isDisabled("#continuumProbe"));
  assert.deepEqual(errors,[]);
  console.log(mobile?"phone":"desktop",checked,"continuum fields, frame selection and history export");
  await page.close();
}
(async()=>{
  const browser = await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {await check(browser,true);await check(browser,false);}
  finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
