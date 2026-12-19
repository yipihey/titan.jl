// Verify outward moves on a mobile view against a pinned branch history.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [source,reference,through="1131",run="run99"] = process.argv.slice(2);
const keys = ["surface_start_step","surface_flow","surface_shift","surface_growth",
              "surface_flow_radius","surface_inflow_rate"];

(async()=>{
  const target = new URL(source);
  target.searchParams.set("run",run);
  target.searchParams.set("view","accretion");
  const expected = read(reference);
  const start = expected[0].surface_start_step;
  assert.equal(expected.length,Number(through)-start);
  assert(expected.every((r,i)=>r.step===start+1+i && r.surface_start_step===start));
  assert(expected.some(r=>r.selection_solar>0));
  if (run==="run99") {
    assert.equal(start,1059);
    assert(expected[1131-1060].selection_solar>0);
  }
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    await page.goto(target.href);
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#ty"),"@accretion");
    assert(await page.isVisible("#accretionInfo"));
    const history = new Map((await download(page,"#trackCSV")).map(r=>[r.step,r]));
    for (const key of keys) {
      assert(Number.isNaN(history.get(start)[key]));
      for (const row of expected) {
        const actual = history.get(row.step)[key];
        // Compare against the unrounded budget, allowing for subtraction,
        // conversion to years and division by the step duration.
        assert(Math.abs(actual-row[key])<=4*Number.EPSILON*Math.abs(row[key]),key+" at "+row.step);
      }
    }
    assert.deepEqual(errors,[]);
    console.log("Verified",keys.length,"fields across",expected.length,"intervals through",through);
  } finally {
    await browser.close();
  }
})().catch(e=>{console.error(e);process.exitCode=1;});
