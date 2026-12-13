// node test/explorer_heat.cjs EXPLORER_URL faces.csv [candidate.html]
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,file,candidate] = process.argv.slice(2);
const records = read(file);
async function check(browser,width) {
  const phone = width===375;
  const page = await browser.newPage({viewport:{width,height:812},isMobile:phone,hasTouch:phone});
  const errors = [];
  page.on("pageerror",err=>errors.push(String(err)));
  if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready);
  assert(await page.isVisible("#heatAudit"));
  const initial = Number(await page.inputValue("#heatZone"));
  const zones = records.filter(r=>r.bins===1).map(r=>r.shell);
  assert.equal(await page.locator("#heatZone option").count(),zones.length);
  assert.match(await page.textContent("#heatIdentity"),/SHA-256 [a-f0-9]{64}$/);
  await page.click("#heatStep");
  assert.equal(await page.evaluate(()=>{
    const {ST,RUNS} = window.__ex;
    return RUNS[ST.run].frames[ST.i].s.step;
  }),records[0].step);
  for (const zone of new Set([initial,zones[0],zones.at(-1)])) {
    await page.selectOption("#heatZone",String(zone));
    const text = await page.locator("#heatTable tr").evaluateAll(rows=>
      rows.map(tr=>[...tr.cells].map(td=>td.textContent)));
    const expected = records.filter(r=>r.shell===zone);
    assert.equal(text.length,expected.length);
    for (const [i,r] of expected.entries()) {
      assert.equal(+text[i][0],r.accepted);
      assert.equal(+text[i][7],r.bins);
      for (const [j,key] of ["heat_erg","endpoint_estimate_erg","T_K","inner_erg","outer_erg","second_half_outer_erg"].entries()) {
        const value = text[i][1+j], ref = r[key];
        if (Number.isNaN(ref)) assert.equal(value,"–");
        else assert(Math.abs(Number(value)-ref)<=0.005*Math.abs(ref),[key,value,ref].join(" "));
      }
    }
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
  }
  const saved = await download(page,"#heatCSV");
  assert.equal(saved.length,records.length);
  for (const [i,record] of records.entries()) {
    for (const key of Object.keys(record)) assert.equal(saved[i][key],record[key],key);
    assert(saved[i].dt_s>0 && saved[i].time_s>0);
  }
  assert.deepEqual(errors,[]);
  console.log({width,initial,rows:saved.length,checked:saved.length*Object.keys(records[0]).length});
  await page.close();
}
(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {for(const width of [375,1280]) await check(browser,width);}
  finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
