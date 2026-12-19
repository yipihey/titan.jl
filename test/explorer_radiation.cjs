// node test/explorer_radiation.cjs URL_TO_RUN30 balance.csv radiation.csv
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const [url, balance, stage] = process.argv.slice(2);
function read(file) {
  const [header,...lines] = fs.readFileSync(file,"utf8").trim().split(/\r?\n/);
  const keys = header.split(",").map(k=>k.replaceAll('"',''));
  return lines.map(line=>Object.fromEntries(line.split(",").map((v,i)=>[keys[i],v.replaceAll('"','')])));
}
const expected = read(balance), stages = read(stage);
async function verify(browser,mobile) {
  const page = await browser.newPage({viewport:{width:mobile?375:1280,height:812},isMobile:mobile,hasTouch:mobile});
  const errors=[];
  page.on("pageerror",e=>errors.push(String(e)));
  page.on("console",m=>{if(m.type()==="error") errors.push(m.text())});
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready);
  assert(await page.isVisible("#radAudit"));
  assert.match(await page.textContent("#radWarning"),/358, 359, 367/);
  await page.selectOption("#radStep","359");
  assert.equal(await page.evaluate(()=>window.__ex.ST.i),359);
  assert.match(await page.textContent("#radValues"),/mask at returnon/);
  await page.selectOption("#radGroup","2");
  assert.match(await page.textContent("#radValues"),/mask at returnoff/);
  await page.evaluate(()=>window.__ex.seek(360));
  assert.equal(await page.textContent("#radValues"),"");
  assert.match(await page.textContent("#radCoverage"),/360 has no replay/);
  await page.selectOption("#radGroup","1");
  await page.selectOption("#radStep","367");
  await page.evaluate(async()=>{
    const {RUNS,ST,refresh}=window.__ex;
    RUNS[ST.run].v="force-refresh";
    await refresh();
  });
  assert.match(await page.textContent("#radValues"),/9\.31%/);
  assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
  const [download]=await Promise.all([page.waitForEvent("download"),page.click("#radCSV")]);
  const rows=read(await download.path());
  assert.equal(rows.length,expected.length);
  const provenance = await page.evaluate(()=>window.__ex.RUNS[window.__ex.ST.run].source.provenance_id);
  rows.forEach((r,i)=>{
    assert.equal(r.provenance_sha256,provenance);
    for(const [k,v] of Object.entries(expected[i]))
      if(k==="last_mask")assert.equal(r[k],v);else assert.equal(+r[k],+v);
    for(const [point,col] of [["midpoint","mid_residual"],["endpoint","end_residual"]]){
      const m=stages.find(s=>s.point===point && s.step===r.step && s.group===r.group);
      assert.equal(+r[col],+m.residual);
      assert.equal(+r.time_s,+m.time_s);
    }
  });
  await page.selectOption("#run","run25");
  await page.waitForSelector("#radAudit",{state:"hidden"});
  assert.deepEqual(errors,[]);
  console.log(mobile?"phone":"desktop",rows.length,"matched group balances, refresh, gaps and run switch checked");
  await page.close();
}
(async()=>{
  const browser=await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1","--num-raster-threads=1","--js-flags=--single-threaded"]});
  try {await verify(browser,true);await verify(browser,false);}
  finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
