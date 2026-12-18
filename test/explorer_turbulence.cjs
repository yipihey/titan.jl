// Exercise public deep links, the probe and signed CSV exports on a live Run 99.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [source,reference] = process.argv.slice(2);

(async()=>{
  const target = new URL(source);
  const expected = read(reference);
  const [before,after] = expected;
  assert.equal(expected.length,2);
  assert(before.parcel_speed>0 && after.parcel_speed===0 && after.cv_w>0);
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    for (const field of ["parcel_speed","parcel_buoyancy"]) {
      target.search = new URLSearchParams({run:"run99",view:"convection",field,
                                         zone:after.zone,step:after.step});
      await page.goto(target.href);
      await page.waitForFunction(()=>window.__ready);
      assert.equal(await page.inputValue("#field"),field);
      assert.equal(+await page.inputValue("#zone"),after.zone);
      const card = await page.evaluate(key=>{
        const i = PANELS.findIndex(p=>p.face && p.c.some(([name])=>name===key));
        const box = document.getElementById("pcard"+i).getBoundingClientRect();
        return [box.top<innerHeight && box.bottom>0,!PANELS[i].abs && !PANELS[i].log];
      },field);
      assert.deepEqual(card,[true,true]);
      const row = (await download(page,"#profileCSV"))[after.zone-1];
      assert.equal(row.step,after.step);
      for (const k of ["parcel_speed","parcel_buoyancy","cv_w","parcel_flux"]) {
        assert(row[k]===after[k],k);
      }
      await page.click("#trackZone");
      const history = new Map((await download(page,"#trackCSV")).map(r=>[r.step,r]));
      for (const sample of expected) {
        assert(history.get(sample.step)["zone_"+sample.zone+"_"+field]===sample[field]);
      }
    }
    assert.deepEqual(errors,[]);
    console.log("Run 99 face speed and buoyancy match the mobile probe and both exports.");
  } finally {
    await browser.close();
  }
})().catch(e=>{console.error(e);process.exitCode=1;});
