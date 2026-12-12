// node test/coupled_explorer.cjs URL_WITH_RUN MANAGED_H2_RUN
// Compare the time series and each probed profile to the raw run directory.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const [url,dir] = process.argv.slice(2);
const read = file => fs.readFileSync(path.join(dir,file));
const rows = file => {
  const [header,...data] = read(file).toString().trim().split("\n");
  const keys = header.split(",");
  return data.map(line=>Object.fromEntries(line.split(",").map((x,i)=>[keys[i],+x])));
};

(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    assert(await page.isVisible("#h2coupled"));
    assert(!(await page.isVisible("#h2fixed")));
    const data = await page.evaluate(()=>{
      const {ST,RUNS} = window.__ex;
      return RUNS[ST.run].frames.map(({f,s})=>({s,f:Object.fromEntries(
        Object.keys(f).filter(k=>k.startsWith("h2_")).map(k=>[k,Array.from(f[k])])
      )}));
    });
    const diagnostic = rows("diagnostics.csv"), budget = rows("conservation.csv");
    const raw = read("export/frames.f32"), meta = JSON.parse(read("export/frames.json"));
    assert.equal(data.length,diagnostic.length);
    assert(data.length>=2);
    let samples=0;
    for (const [i,{s,f}] of data.entries()) {
      assert.equal(s.step,diagnostic[i].step);
      assert.equal(s.h2_escape,diagnostic[i].h2_escape);
      assert.equal(s.h2_closure,diagnostic[i].h2_closure);
      const step = budget.find(row=>row.step===s.step);
      for (const k of ["h2_escaped_erg","h2_held_erg"])
        assert.equal(s[k]??null,step?.[k]??null);
      const {off,n} = meta.frames[i];
      for (const k of ["h2_L","h2_ortho","h2_div","h2_absorbed","h2_line_net"]) {
        const j = meta.fields.findIndex(([name])=>k===name);
        assert(j>=0);
        for (let z=0;z<n;z++) {
          assert.equal(f[k][z],raw.readFloatLE(off+4*(j*n+z)));
          samples++;
        }
      }
    }
    await page.selectOption("#field","h2_line_net");
    await page.locator("#profiles_h2 canvas").first().tap();
    const z = Number(await page.inputValue("#zone"))-1;
    const i = await page.evaluate(()=>window.__ex.ST.i);
    assert.equal(+await page.textContent("#sample"),+data[i].f.h2_line_net[z].toPrecision(9));
    await page.selectOption("#ty","h2_escaped_erg");
    assert.deepEqual(errors,[]);
    console.log(data.length,"frames,",samples,"H₂ samples,",budget.length,"step budgets");
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
