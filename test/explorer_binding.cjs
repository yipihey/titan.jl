// node test/explorer_binding.cjs 'URL?run=run56&view=binding' binding.csv
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,file] = process.argv.slice(2);
(async()=>{
  const reference = read(file);
  assert(reference.length>0);
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#ty"),"centre_binding_over_lines");
    assert.equal(await page.inputValue("#tx"),"step");
    assert.match(await page.textContent("#chemNote"),/continuum return/);
    await page.evaluate(()=>{
      for (const [a,b] of [[NaN,1],[1,NaN],[1,0],[0,0],[1,-1],[1,Infinity]]) {
        if (!Number.isNaN(bindingRatio(a,b))) throw Error("Invalid ratio accepted");
      }
      if (bindingRatio(0,1)!==0 || bindingRatio(-1,1)!==-D0_H2) throw Error("Signed rate lost");
    });
    for (const site of ["centre","peak"]) for (const name of ["h2_binding","binding_over_lines"]) {
      await page.selectOption("#ty",site+"_"+name,{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/equation of state/);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    const history = await download(page,"#trackCSV");
    const logs = await page.evaluate(()=>{
      const {RUNS,ST}=window.__ex;
      return Object.fromEntries(RUNS[ST.run].frames.map(fr=>[fr.s.step,fr.f.logrho[0]]));
    });
    let worst = 0;
    for (const r of reference) {
      const h = history.find(s=>s.step===r.step);
      assert.equal(h.time_s,r.time_s);
      assert.equal(h.centre_binding_over_lines,r.centre_ratio);
      // Rates match the decoded export. Only log10(rho) is rounded
      // when converting power per volume to power per gram.
      const bound = Math.expm1(Math.LN10 * Math.abs(logs[r.step]) / (2**24-1)) + 4*Number.EPSILON;
      for (const [a,b] of [[h.centre_h2_binding,r.centre_binding_erg_g_s],
                          [-h.centre_line_heating,r.centre_line_loss_erg_g_s]]) {
        const err = b===0 ? Math.abs(a) : Math.abs(a/b-1);
        assert(err<=bound,`step ${r.step} relative error ${err} > ${bound}`);
        worst=Math.max(worst,err);
      }
    }
    let count=0;
    for (const r of [reference[0],reference.reduce((a,b)=>b.centre_ratio>a.centre_ratio?b:a),reference.at(-1)]) {
      const h = history.find(s=>s.step===r.step);
      await page.evaluate(k=>{
        const {RUNS,ST,seek}=window.__ex;
        seek(RUNS[ST.run].frames.findIndex(fr=>fr.s.step===k));
      },r.step);
      const profile = await download(page,"#profileCSV");
      assert(profile.length>0);
      for (const p of profile) {
        const q = p.h2_rate_neutral * (4.478007 * 1.602176634e-12);
        assert.equal(p.step,r.step);
        assert.equal(p.h2_binding,q / 10**p.logrho);
        assert.equal(p.binding_over_lines,p.h2_line_net>0 ? q/p.h2_line_net : NaN);
        for (const [site,i] of [["centre",1],["peak",h.peak_zone]]) if (p.zone===i) {
          assert.equal(h[site+"_h2_binding"],p.h2_binding);
          assert.equal(h[site+"_binding_over_lines"],p.binding_over_lines);
        }
        count++;
      }
    }
    assert.deepEqual(errors,[]);
    console.log(reference.length,"steps",count,"shell samples, max relative power error",worst);
  } finally { await browser.close() }
})().catch(e=>{console.error(e);process.exitCode=1});
