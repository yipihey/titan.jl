// Compare the mobile plot's history export with the Run 36 energy ledger.
// node test/explorer_step_energy.cjs URL conservation.csv [candidate.html]
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,file,candidate] = process.argv.slice(2);
(async()=>{
  const ledger = read(file);
  assert.equal(ledger.length,512);
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const name = "step_imbalance_fraction";
    await page.selectOption("#ty",name,{timeout:4000});
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    const history = await download(page,"#trackCSV");
    assert.equal(history.length,ledger.length+1);
    assert(Number.isNaN(history[0][name]));
    let saturated = 0;
    for (const row of ledger) {
      const scale = Math.abs(row.dE_tot)+Math.abs(row.flux_work)+Math.abs(row.src_net);
      const expected = row.imbalance / scale;
      assert.equal(history[row.step].step,row.step);
      assert.equal(history[row.step][name],expected);
      if (row.step>=137) {
        assert.equal(expected,1);
        saturated++;
      }
    }
    assert.equal(saturated,376);
    assert(await page.evaluate(()=>{
      const input = {dE_tot:0,flux_work:0,src_net:0,imbalance:0};
      return Number.isNaN(stepImbalance(input)) &&
             Number.isNaN(stepImbalance({...input,src_net:null,flux_work:1})) &&
             stepImbalance({...input,src_net:2,imbalance:-2})===-1;
    }));
    assert.deepEqual(errors,[]);
    console.log({steps:ledger.length,saturated});
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1});
