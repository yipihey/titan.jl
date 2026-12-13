// node test/explorer_stress.cjs URL?run=run32 pressure.csv
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const [url,reference] = process.argv.slice(2);
const [head,...lines] = fs.readFileSync(reference,"utf8").trim().split(/\r?\n/);
const columns=head.split(",");
const rows=lines.map(line=>Object.fromEntries(line.split(",").map((x,i)=>[columns[i],Number(x)])));
async function csv(page,id) {
  const [file]=await Promise.all([page.waitForEvent("download"),page.click(id)]);
  const [header,...body]=fs.readFileSync(await file.path(),"utf8").trimEnd().split(/\r?\n/);
  const fields=JSON.parse("["+header+"]");
  return body.map(line=>Object.fromEntries(line.split(",").map((x,i)=>[fields[i],x===""?NaN:Number(x)])));
}
async function check(browser,width) {
  const page=await browser.newPage({viewport:{width,height:812},isMobile:width<500,hasTouch:width<500});
  const errors=[];
  page.on("pageerror",e=>errors.push(String(e)));
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready);
  assert(rows.length>0);
  const gaps = await page.evaluate(()=>{
    const {RUNS,ST}=window.__ex;
    const d={...RUNS[ST.run].desc};
    const n=stressGroups(d);
    delete d.f_1;
    const one={f_1:[1/3],logE_1:[0]};
    return [n,stressGroups(d),radialStress(one,1,0),
      ...[NaN,-1,1.1].map(x=>Number.isNaN(radialStress({...one,f_1:[x]},1,0))),
      Number.isNaN(radialStress({...one,logE_1:[NaN]},1,0))];
  });
  assert.deepEqual(gaps,[6,0,1/3,true,true,true,true]);
  await page.selectOption("#ty","centre_lte_pressure_ratio");
  const data=await page.evaluate(records=>{
    const {RUNS,ST}=window.__ex;
    const frames=RUNS[ST.run].frames;
    return records.map(({step,zone})=>{
      const {f,s}=frames.find(q=>q.s.step===step);
      const i=zone-1;
      const logs=Object.keys(f).filter(k=>/^logE_\d+$/.test(k)).map(k=>Math.abs(f[k][i]));
      return {stress:f.radial_stress[i],ratio:f.lte_pressure_ratio[i],centre:s.centre_lte_pressure_ratio,
        logT:f.logT[i],maxLog:Math.max(...logs)};
    });
  },rows);
  const history=await csv(page,"#trackCSV");
  let worst=0;
  for (const [i,r] of rows.entries()) {
    const d=data[i];
    // Positive terms. Bound errors in the Float32 logarithms of E and T
    // and the relative rounding of the Eddington factors.
    const bound=Math.expm1((Math.LN10*(d.maxLog+4*Math.abs(d.logT))+2)*2**-24);
    assert(Number.isFinite(bound) && bound>0);
    for (const ratio of [d.stress/r.rad_lo,d.ratio/(r.eq_lo/r.rad_lo)]) {
      const error=Math.abs(ratio-1);
      assert(error<=bound,JSON.stringify({r,d,error,bound}));
      worst=Math.max(worst,error);
    }
    if (r.zone===1) {
      assert.equal(d.ratio,d.centre);
      assert.equal(history.find(h=>h.step===r.step).centre_lte_pressure_ratio,d.ratio);
    }
  }
  const last=rows.at(-1);
  await page.evaluate(step=>{
    const {ST,seek,RUNS}=window.__ex;
    seek(RUNS[ST.run].frames.findIndex(f=>f.s.step===step));
  },last.step);
  await page.selectOption("#field","lte_pressure_ratio");
  await page.fill("#zone",String(last.zone));
  assert.equal(Number(await page.textContent("#sample")),Number(data.at(-1).ratio.toPrecision(9)));
  const profile=await csv(page,"#profileCSV");
  assert.equal(profile[last.zone-1].radial_stress,data.at(-1).stress);
  assert.equal(profile[last.zone-1].lte_pressure_ratio,data.at(-1).ratio);
  assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
  assert.deepEqual(errors,[]);
  console.log({width,checked:rows.length,worst});
  await page.close();
}
(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try { for (const width of [375,1280]) await check(browser,width); }
  finally { await browser.close(); }
})();
