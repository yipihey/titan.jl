// node test/h2_explorer.cjs EXPLORER_URL H2_CHECK_OUTPUT
// Verify the public data model using only the local solver CSVs as the oracle.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const [url, root] = process.argv.slice(2);
function rows(file) {
  const [header,...data] = fs.readFileSync(path.join(root,file),"utf8").trim().split("\n");
  const keys = header.split(",");
  return data.map(line => {
    const values = line.split(",");
    return Object.fromEntries(keys.map((key,i)=>[key,values[i]]));
  });
}
(async () => {
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const phone = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    phone.on("pageerror", e => errors.push(String(e)));
    await phone.goto(url);
    await phone.waitForFunction(() => window.__ready);
    assert.equal(await phone.evaluate(() =>
      outsideH2Tables(Float32Array.from([99,100,6000,6001],Math.log10))),2);
    const runs = await phone.evaluate(()=>window.__ex.MAN.runs);
    for (const label of ["cloud","dense","bounce"]) {
      const run = runs.find(r => r.label === "H2-"+label);
      assert(run);
      const link = new URL(url);
      link.searchParams.set("run",run.name);
      await phone.goto(link.href);
      await phone.waitForFunction(() => window.__ready);
      assert.equal(await phone.inputValue("#run"),run.name);
      assert(await phone.isVisible("#sec_h2"));
      const data = await phone.evaluate(() => {
        const {ST,RUNS} = window.__ex, frame = RUNS[ST.run].frames[0];
        return {s:frame.s,f:Object.fromEntries(Object.keys(frame.f).filter(k=>k.startsWith("h2_"))
                  .map(k=>[k,Array.from(frame.f[k])]))};
      });
      const ref = rows("iterated/native.csv").find(x=>x.fixture===label);
      assert.equal(data.s.h2_escape,+ref.escaping_erg_s);
      assert.equal(data.s.h2_closure,+ref.closure_l1);
      const gas = rows(label+".csv"), line = rows("iterated/"+label+"-native.csv");
      const spin = rows("iterated/"+label+"-spin.csv");
      for (const [k,values] of Object.entries({
        h2_line_net:line.map(x=>+x.net), h2_div:line.map(x=>+x.flux_divergence),
        h2_ortho:spin.map(x=>+x.ortho), h2_L:line.map(x=>x.L_outer/3.828e33),
        h2_ir:gas.map(x=>+x.analytic_ir)
      })) assert.deepEqual(data.f[k],values.map(Math.fround));
      const outside = gas.filter(x=>x.T_K<100 || x.T_K>6000).length;
      assert.equal(await phone.isVisible("#h2range"),outside>0);
      if (outside) assert((await phone.textContent("#h2range")).startsWith(outside+" of "));
      await phone.selectOption("#field","h2_line_net");
      await phone.locator("#profiles_h2 canvas").first().tap();
      const zone = +await phone.inputValue("#zone");
      assert.equal(+await phone.textContent("#sample"),+data.f.h2_line_net[zone-1].toPrecision(9));
      assert(await phone.evaluate(()=>document.documentElement.scrollWidth <= innerWidth));
      assert.equal(await phone.textContent("#warning"),"");
      console.log(label,gas.length,"zones, escaping erg/s",data.s.h2_escape,"outside common range",outside);
    }
    assert.deepEqual(errors,[]);
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
