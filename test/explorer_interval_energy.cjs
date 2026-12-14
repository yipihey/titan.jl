// Verify the mobile history and interval exports against a Run 60 ledger.
// node test/explorer_interval_energy.cjs URL_WITH_RUN PREFIX/conservation.csv [PREFIX/radiation_budget.csv [WORK_PREFIX]]
const assert = require("node:assert/strict");
const {chromium}=require("playwright");
const {read,download}=require("./explorer_numeric_csv.cjs");
const [url,ledger,radiation,work]=process.argv.slice(2);
async function verifyWork(p,root) {
  const steps=read(root+"/solver.csv"), stages=read(root+"/h2_stages.csv");
  const seek=k=>p.evaluate(k=>{
    const {RUNS,ST,seek}=window.__ex;
    seek(RUNS[ST.run].frames.findIndex(f=>f.s.step===k));
  },k);
  for (const [start,end,reversals,dropStep] of [[136,143,2,140],[265,266,NaN,NaN],[454,461,4,458]]) {
    await seek(start);
    await p.click("#pin");
    await seek(end);
    const [v]=await download(p,"#intervalCSV");
    const sum=(rows,key)=>rows.filter(r=>r.step>start && r.step<=end).reduce((x,r)=>x+r[key],0);
    assert.equal(v.from_step,start);
    assert.equal(v.to_step,end);
    assert.equal(v.accepted_newton,sum(steps,"newton"));
    assert.equal(v.accepted_h2_gas_solves,sum(stages,"solves"));
    assert.equal(v.gmres,sum(steps,"gmres"));
    assert.equal(v.dt_comparisons,end-start);
    assert.equal(v.dt_reversals,reversals);
    assert.equal(v.dt_largest_drop_step,dropStep);
    const dt=k=>steps.find(r=>r.step===k).dt_s;
    assert.equal(v.dt_largest_drop_fraction,dropStep ? (dt(dropStep-1)-dt(dropStep))/dt(dropStep-1) : 0);
    assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    await p.click("#pin");
  }
}
(async()=>{
  const data=read(ledger).filter(row=>row.step>173 && row.step<=193);
  assert.equal(data.length,20);
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const p=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    p.on("pageerror",e=>errors.push(String(e)));
    await p.goto(url);
    await p.waitForFunction(()=>window.__ready);
    const scale="radiation_gross_per_h2";
    if (new URL(url).searchParams.get("view")==="radiation-scale") {
      assert.equal(await p.inputValue("#ty"),scale);
      assert.match(await p.textContent("#chemNote"),/comparison scale/);
    }
    const name="step_imbalance_per_h2";
    await p.selectOption("#ty",name,{timeout:4000});
    const history=await download(p,"#trackCSV");
    if (radiation) {
      const energy=new Map(read(ledger).map(r=>[r.step,Math.abs(r.h2_escaped_erg)]));
      assert(Number.isNaN(history[0][scale]));
      const rows=read(radiation);
      assert(rows.length>0);
      for (const r of rows) {
        const escaped=energy.get(r.step);
        assert(Number.isFinite(escaped));
        assert.equal(history[r.step][scale],escaped ? r.absolute_erg/escaped : NaN);
      }
      console.log("Verified",rows.length,"continuum residual ratios");
    }
    for (const r of data) {
      assert.equal(history[r.step].step,r.step);
      assert.equal(history[r.step][name],r.imbalance/Math.abs(r.h2_escaped_erg));
    }
    await p.evaluate(()=>window.__ex.seek(193));
    await p.click("#pin");
    await p.evaluate(()=>window.__ex.seek(173));
    const [span]=await download(p,"#intervalCSV");
    assert.equal(span.accepted,data.length);
    const total=f=>data.reduce((acc,r)=>acc+f(r),0);
    const escaped=total(r=>Math.abs(r.h2_escaped_erg));
    const absolute=total(r=>Math.abs(r.imbalance));
    // Reference adds the terms in order without compensation.
    const close=(a,b,scale)=>assert(Math.abs(a-b)<=data.length*Number.EPSILON*scale);
    close(span.imbalance_erg,total(r=>r.imbalance),absolute);
    close(span.abs_imbalance_erg,absolute,absolute);
    close(span.abs_h2_escaped_erg,escaped,escaped);
    close(span.abs_imbalance_per_h2,absolute/escaped,absolute/escaped);
    const peak=data.reduce((a,b)=>Math.abs(a.imbalance)>=Math.abs(b.imbalance) ? a : b);
    assert.equal(span.peak_imbalance_step,peak.step);
    assert.equal(span.peak_imbalance_erg,peak.imbalance);
    const peakChip=p.locator("#intervalChips .chip").filter({hasText:"peak imbalance"});
    assert.match(await peakChip.locator("b").textContent(),new RegExp("step "+peak.step+"$"));
    assert(await p.evaluate(()=>{
      const rows=[1e25,1,-1e25].map(imbalance=>({imbalance,h2_escaped_erg:0}));
      const a=intervalEnergy(rows,0,3);
      rows[1].imbalance=NaN;
      const b=intervalEnergy(rows,0,3);
      const bad=parsePerf("step,t_s,dt_s,time_lo_s\n1,2,1,0\n2,3,1,0\n",
        [{s:{step:1,time_s:2,time_lo_s:1e-17,dt_s:1,imbalance:4,h2_escaped_erg:5}},
         {s:{step:2,time_s:3,time_lo_s:0,dt_s:2,imbalance:4,h2_escaped_erg:5}}]);
      return a.imbalance_erg===1 && Number.isNaN(a.abs_imbalance_per_h2) &&
        Number.isNaN(b.peak_imbalance_step) && Number.isNaN(b.abs_imbalance_erg) &&
        b.abs_h2_escaped_erg===0 && bad.every(o=>Number.isNaN(o.imbalance)&&Number.isNaN(o.h2_escaped_erg))
        && document.documentElement.scrollWidth<=innerWidth;
    }));
    if (work) {
      await p.click("#pin");
      await verifyWork(p,work);
    }
    assert.deepEqual(errors,[]);
    console.log(JSON.stringify(Object.fromEntries(Object.entries(span).filter(([,x])=>Number.isFinite(x)))));
  } finally {await browser.close()}
})().catch(err=>{console.error(err);process.exitCode=1});
