// node test/explorer_resolution.cjs EXPLORER_URL cloud_resolution.csv [candidate.html]
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const [url, file, candidate] = process.argv.slice(2);
const {read,download} = require("./explorer_numeric_csv.cjs");
(async()=>{
  const reference = read(file);
  const browser = await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    for (const name of ["centre_jeans_cm","peak_jeans_over_dr","min_jeans_zone","min_jeans_over_dr"]) {
      await page.selectOption("#ty",name,{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/Jeans length/);
      assert(await page.isVisible("#chemNote"));
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    const history = await download(page,"#trackCSV");
    let count=0, largest=0;
    for (const step of new Set(reference.map(r=>r.step))) {
      await page.evaluate(k=>{
        const {RUNS,ST,seek}=window.__ex;
        seek(RUNS[ST.run].frames.findIndex(f=>f.s.step===k));
      },step);
      const profile = await download(page,"#profileCSV");
      const ref = reference.filter(r=>r.step===step);
      assert.equal(profile.length,ref.length);
      // Bound separate Float32 errors in u, log density, and both log radii.
      // The reference uses the identical saved Mach number. Half a spacing
      // in log10 x gives the multiplicative envelope 10^(half spacing).
      const logBound = x=>Math.expm1(Math.LN10*Math.abs(Math.log10(x))*2**-24);
      let inner=0, previousBound=0;
      for (const [i,r] of ref.entries()) {
        const p = profile[i];
        assert.equal(p.step,step); assert.equal(p.zone,r.zone);
        const widthBound = (r.outer_cm*logBound(r.outer_cm/6.957e10)+
                            (i ? inner*logBound(inner/6.957e10) : 0))/r.dr_cm;
        assert(widthBound < 1);
        assert(Math.abs(p.dr_cm/r.dr_cm-1)<=widthBound+32*Number.EPSILON);
        if (i===0) assert(Number.isNaN(p.width_ratio));
        else {
          const bound=(widthBound+previousBound)/(1-previousBound);
          const expected=r.dr_cm/ref[i-1].dr_cm;
          assert(Math.abs(p.width_ratio/expected-1)<=bound+32*Number.EPSILON);
        }
        previousBound=widthBound;
        const lengthBound = (1+2**-24)*Math.sqrt(1+logBound(r.rho_g_cm3))-1;
        for (const k of ["jeans_cm","jeans_over_dr"]) {
          const delta = Math.abs(p[k]/r[k]-1);
          const bound = k==="jeans_cm" ? lengthBound : (lengthBound+widthBound)/(1-widthBound);
          assert(delta<=bound+32*Number.EPSILON,JSON.stringify({step,i,k,delta,bound}));
          largest = Math.max(largest,delta); count++;
        }
        inner = r.outer_cm;
      }
      const h = history.find(r=>r.step===step);
      const min = profile.reduce((a,b)=>a.jeans_over_dr<=b.jeans_over_dr?a:b);
      assert.equal(h.min_jeans_zone,min.zone);
      assert.equal(h.min_jeans_over_dr,min.jeans_over_dr);
      assert.equal(h.centre_jeans_cm,profile[0].jeans_cm);
      assert.equal(h.peak_jeans_over_dr,profile[h.peak_zone-1].jeans_over_dr);
    }
    assert(await page.evaluate(()=>{
      const widths = shellWidths([0,0,NaN,1,2]);
      if (widths[0]!==R_SUN_CM || !widths.slice(1,4).every(Number.isNaN) || widths[4]!==90*R_SUN_CM)
        return false;
      const f = {logrho:[-20,-20],logr_o:[0,1],cv_mach:[0.1,0.1],u:[1,-1]};
      return minimumZone([1,1])===0 && ["u","cv_mach","logr_o","logrho"].every(k=>{
        const p = jeansProfile({...f,[k]:[f[k][0],k==="logrho"?NaN:0]});
        return Number.isNaN(p.jeans_over_dr[1]) && Number.isNaN(minimumZone(p.jeans_over_dr));
      });
    }));
    assert(count>0); assert.deepEqual(errors,[]);
    console.log({count,largest});
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
