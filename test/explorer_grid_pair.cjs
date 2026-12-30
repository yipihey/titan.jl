// Exercise an explicit pair across a gap in the numbering, at equal physical times.
const assert=require("node:assert/strict");
const {chromium}=require("playwright");
const {download}=require("./explorer_numeric_csv.cjs");
(async()=>{
  const browser=await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>{errors.push(e.message);console.error(e.message)});
    await page.goto(process.argv[2]+"?run=run113&compare=run108&view=gravity-deficit&step=10&zone=144");
    await page.waitForFunction(()=>window.__ready,null,{timeout:60000});
    for(const [id,value] of Object.entries({run:"run113",ovr:"run108",mtch:"time_s",field:"gravity_deficit_est",zone:"144"})){
      assert.equal(await page.inputValue("#"+id),value,id);
    }
    const ids=await page.locator("#run option").evaluateAll(opts=>opts.map(o=>o.value));
    assert(ids.includes("run110") && !ids.includes("run111"));
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    await page.evaluate(()=>refresh());
    const rows=await download(page,"#profileCSV");
    assert.equal(rows.length,233);
    assert.equal(rows[0].step,10);
    assert.deepEqual(errors,[]);
    console.log("mobile grid pair",ids,rows.length,rows[0].step);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1});
