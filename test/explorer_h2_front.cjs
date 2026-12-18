// node test/explorer_h2_front.cjs LOCAL_RUN_URL MANAGED_RUN
// Read the published Float32 columns independently of the browser decoder.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {download} = require("./explorer_numeric_csv.cjs");
const fs = require("node:fs");
const path = require("node:path");
const [url,root] = process.argv.slice(2);

(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    const target = new URL(url);
    target.searchParams.set("view","h2-front");
    await page.goto(target.href);
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#ty"),"h2_front_radius");
    for (const name of ["zones","radius","mass","jump"]) {
      await page.selectOption("#ty","h2_front_"+name,{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/whole shells/);
      assert(await page.isVisible("#chemNote"));
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    assert(await page.evaluate(()=>{
      const test = (xH2,logr_o=[0,1,2])=>molecularCore({xH2,logr_o,logm_o:[1,2,3]});
      const v = test([.25,.5,.4]);
      return v.molecular_zones===0 && v.h2_front_zones===1 && v.h2_front_jump===.25 &&
        v.h2_front_mass===10 && v.h2_front_radius===R_SUN_CM &&
        test([.5,.4,.9]).molecular_zones===1 &&
        [[.5,.4,.9],[.1,.2,.3],[.1,NaN,.9],[-1,.6,.7],[.1,.6,1.2],[]].every(
          x=>Number.isNaN(test(x).h2_front_zones)) &&
        Number.isNaN(test([.1,.6,.9],[NaN,1,2]).h2_front_radius);
    }));
    const history = await download(page,"#trackCSV");
    const read = name=>fs.readFileSync(path.join(root,"export",name));
    const {fields,frames,scalars} = JSON.parse(read("frames.json"));
    const raw = read("frames.f32"), get = key=>fields.findIndex(([k])=>k===key);
    let found = 0;
    for (const [i,s] of history.entries()) {
      const {n,off,s:state} = frames[i];
      assert.equal(s.step,state[scalars.indexOf("step")]);
      const value = (name,k)=>raw.readFloatLE(off+4*(get(name)*n+k));
      const x = Array.from({length:n},(_,k)=>value("xH2",k));
      const first = x.findIndex(v=>v>=.5);
      if (first<1 || !x.every(v=>v>=0 && v<=1)) {
        for (const key of ["zones","radius","mass","jump"])
          assert(Number.isNaN(s["h2_front_"+key]));
        continue;
      }
      ++found;
      assert.equal(s.h2_front_zones,first);
      assert.equal(s.h2_front_radius,6.957e10*10**value("logr_o",first-1));
      assert.equal(s.h2_front_mass,10**value("logm_o",first-1));
      assert.equal(s.h2_front_jump,x[first]-x[first-1]);
    }
    assert(found>0);
    assert.deepEqual(errors,[]);
    console.log({frames:history.length,found});
  } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
