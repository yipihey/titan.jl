// Check saved nH crossings against HDF5 measurements in check_collapse_brackets.py.
const assert=require("node:assert/strict");
const {chromium}=require("playwright");
const {read,download}=require("./explorer_numeric_csv.cjs");
const [base,table,first="run93",second="run94"]=process.argv.slice(2);

(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    const url=new URL(base);
    url.search=new URLSearchParams({run:first,compare:second,nh:"1e8",side:"before"});
    await page.goto(url.href);
    await page.waitForFunction(()=>window.__ready);
    const key=()=>page.locator("#key").innerText();
    const step=()=>page.evaluate(()=>RUNS[ST.run].frames[ST.i].s.step);
    assert.equal(await page.inputValue("#mtch"),"nH");
    const refs=read(table);
    const opening=refs.filter(r=>r.power===8);
    assert.equal(opening.length,4);
    assert.equal(await step(),opening[0].step);
    assert((await key()).includes(second+" at step "+opening[2].step+" (before nH crossing)"),await key());
    let worst=0;
    for (const p of new Set(refs.map(r=>r.power))) {
      const target=10**p, expected=refs.filter(r=>r.power===p);
      assert.equal(expected.length,4);
      await page.fill("#crossNH",String(target));
      for (const [i,button] of ["Before","After"].entries()) {
        await page.click("#cross"+button);
        assert.equal(await step(),expected[i].step);
        const label=second+" at step "+expected[i+2].step+" ("+button.toLowerCase()+" nH crossing)";
        assert((await key()).includes(label),await key());
      }
      const rows=await download(page,"#crossCSV");
      assert.equal(rows.length,4);
      for (const [i,r] of rows.entries()) {
        const ref=expected[i];
        assert.equal(r.step,ref.step);
        assert.equal(r.target_nH_cm3,target);
        assert.equal(r.x_primordial,.75);
        assert.equal(r.T_c_K,ref.centre_T);
        assert.equal(r.H_in_H2,Math.fround(ref.centre_H2));
        assert.equal(r.D_in_HD,Math.fround(ref.centre_HD));
        assert.equal(r.nH_c_cm3<target,i%2===0);
        const relative=Math.abs(r.nH_c_cm3/ref.nH-1);
        worst=Math.max(worst,relative);
        // Allow a log rounding and power conversion plus the mass and fraction operations.
        assert(relative<=Number.EPSILON*(Math.log(ref.nH/r.x_primordial)+6));
      }
      const delta=(a,b)=>(a.time_s-b.time_s)+(a.time_lo_s-b.time_lo_s);
      for(const r of rows.slice(2)){
        assert.equal(r.delta_min_s,delta(rows[2],rows[1]));
        assert.equal(r.delta_max_s,delta(rows[3],rows[0]));
      }
    }
    await page.evaluate(()=>window.__ex.seek(1));
    assert.match(await key(),/select a crossing endpoint/);
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    await page.fill("#crossNH","1e30");
    assert(await page.isDisabled("#crossAfter"));
    assert(await page.isDisabled("#crossCSV"));
    await page.fill("#crossNH","1e8");
    await page.evaluate(k=>{delete RUNS[k].xp;window.__ex.drawAll()},second);
    assert.match(await page.innerText("#crossRows"),/fraction unavailable/);
    assert.equal((await download(page,"#crossCSV")).length,2);
    await page.selectOption("#mtch","logn_c");
    assert(await page.isVisible("#crossRho"));
    assert(await page.isHidden("#crossNH"));
    assert.deepEqual(errors,[]);
    console.log("Matched",refs.length,"saved states. Largest nH relative error",worst);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
