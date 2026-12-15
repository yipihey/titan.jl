// node test/explorer_cold.cjs URL_WITH_CONVECTION MANAGED_RUN [candidate.html]
// Read a committed prefix of the on-disk Float32 export independently of
// the HTTP decoder. The live browser can have more recent frames.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const {download} = require("./explorer_numeric_csv.cjs");
const [url,dir,candidate] = process.argv.slice(2);
const meta = JSON.parse(fs.readFileSync(path.join(dir,"export/frames.json")));
const raw = fs.readFileSync(path.join(dir,"export/frames.f32"));
const keys = ["coldest_zone","coldest_T_K","coldest_cv_heat","coldest_line_heating","coldest_outer_flux"];

function expected({off,n}) {
  function field(name) {
    const column = meta.fields.findIndex(([key])=>key===name);
    assert(column>=0);
    return Array.from({length:n},(_,i)=>raw.readFloatLE(off+4*(column*n+i)));
  }
  const temp = field("logT");
  if (!temp.every(Number.isFinite)) return keys.map(()=>NaN);
  const i = temp.indexOf(Math.min(...temp));
  const sign = Math.sign(temp[i]-temp[i+1]);
  return [i+1,10**temp[i],field("cv_heat")[i],-field("h2_line_net")[i]/10**field("logrho")[i],
          sign ? sign*field("parcel_flux")[i] : NaN];
}

(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const track = new Map((await download(page,"#trackCSV")).map(r=>[r.step,r]));
    let cold,prior,changes=0;
    for (const frame of meta.frames) {
      const step = frame.s[meta.scalars.indexOf("step")];
      const actual = track.get(step);
      assert(actual);
      const values = expected(frame);
      keys.forEach((key,i)=>{
        const v = values[i];
        // Binary logs are read exactly. The JS engines can round exp10
        // differently. Allow two roundings plus the final division.
        if (i===1 || i===3) {
          if (Number.isFinite(v) && v!==0)
            return assert(Math.abs(actual[key]/v-1)<=4*Number.EPSILON,key+" at "+step);
        }
        assert(actual[key]===v || (Number.isNaN(v)&&Number.isNaN(actual[key])),key+" at "+step);
      });
      if (!cold || actual.coldest_T_K<cold.coldest_T_K) cold=actual;
      if (prior && prior.coldest_zone!==actual.coldest_zone) changes++;
      prior=actual;
    }
    for (const name of keys) {
      await page.selectOption("#ty",name,{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/minimum stored gas temperature/);
    }
    await page.evaluate(step=>{
      const {RUNS,ST,seek}=window.__ex;
      seek(RUNS[ST.run].frames.findIndex(f=>f.s.step===step));
    },cold.step);
    assert((await page.textContent("#coldestShell")).includes("coldest zone "+cold.coldest_zone+" ("));
    await page.tap("#coldestShell",{timeout:3000});
    assert.equal(+await page.inputValue("#zone"),cold.coldest_zone);
    assert.equal(await page.inputValue("#field"),"cv_heat");
    if (await page.isVisible("#heatStep")) {
      await page.click("#heatStep");
      await page.tap("#coldestShell");
      const step = await page.evaluate(()=>{
        const {ST,RUNS}=window.__ex;
        return RUNS[ST.run].frames[ST.i].s.step;
      });
      assert.equal(+await page.inputValue("#heatZone"),track.get(step).coldest_zone);
    }
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth &&
      minimumZone([4,1,1])===1 && Number.isNaN(minimumZone([1,NaN]))));
    assert.deepEqual(errors,[]);
    console.log(JSON.stringify({frames:meta.frames.length,changes,step:cold.step,
      ...Object.fromEntries(keys.map(k=>[k,cold[k]]))}));
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1});
