// node test/explorer_step_accel.cjs BASE_URL faces.csv RUN_ID SOLVER_PREFIX
const fs=require("node:fs");
const assert=require("node:assert/strict");
const {chromium}=require("playwright");
const {download}=require("./explorer_numeric_csv.cjs");
const [base,file,run,solver]=process.argv.slice(2);
const [head,...raw]=fs.readFileSync(file,"utf8").trim().split(/\r?\n/);
const names=head.split(",");
const truth=raw.map(line=>Object.fromEntries(line.split(",").map((x,i)=>[names[i],x])))
  .filter(x=>x.solver===solver && x.point==="after");
assert(truth.length>=5);
const url=new URL(base);
url.searchParams.set("run",run);
url.searchParams.set("view","step-acceleration");
url.searchParams.set("step",truth.at(-1).step);
(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    page.setDefaultTimeout(20000);
    await page.goto(url.href);
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#run"),run);
    assert.equal(await page.inputValue("#ty"),"centre_step_accel");
    const result=await page.evaluate(({truth,solver})=>{
      const {RUNS,ST}=window.__ex;
      const {frames,source}=RUNS[ST.run];
      if (!source.commit.startsWith(solver)) throw Error("Wrong solver");
      function gap(prev,s,f) {
        const fields=stepAcceleration(prev,s,f);
        if (!Object.values(fields).every(arr=>arr.every(Number.isNaN))) throw Error("Expected a gap");
      }
      const [a,b]=frames;
      gap(null,a.s,a.f);
      gap(a,{...b.s,step:a.s.step+2},b.f);
      gap(a,{...b.s,dt_s:0},b.f);
      gap(a,b.s,{...b.f,logr_o:b.f.logr_o.map(x=>x+1)});
      const noGravity={...b.f,mom_gravity:b.f.mom_gravity.map(()=>0)};
      gap({...a,f:noGravity},b.s,noGravity);
      let worst=0;
      for (const row of truth) {
        const fr=frames.find(x=>x.s.step===Number(row.step));
        const i=Number(row.face)-1;
        const value=fr.f.step_accel[i],w=fr.f.step_accel_width[i];
        const diff=Math.abs(value-Number(row.measured));
        if (!(w>0 && Number.isFinite(w) && diff<=w))
          throw Error("Outside velocity width "+row.step+" face "+row.face);
        worst=Math.max(worst,diff/w);
        if (i===0 && fr.s.centre_step_accel!==value) throw Error("History mismatch");
      }
      return {worst,count:truth.length,overflow:document.documentElement.scrollWidth>innerWidth};
    },{truth,solver});
    assert(!result.overflow);
    await page.fill("#zone","1");
    await page.selectOption("#field","step_accel");
    assert.match(await page.textContent("#sample"),/±/);
    assert.match(await page.textContent("#definition"),/accepted step/);
    const profile=await download(page,"#profileCSV");
    const history=await download(page,"#trackCSV");
    assert(Number.isNaN(profile.at(-1).step_accel));
    assert(Number.isNaN(history[0].centre_step_accel));
    const k=Number(truth.at(-1).step);
    assert.equal(profile[0].step,k);
    assert.equal(profile[0].step_accel,history.find(r=>r.step===k).centre_step_accel);
    assert(profile[0].step_accel_width>0);
    await page.evaluate(()=>window.__ex.refresh());
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.evaluate(k=>{
      const {RUNS,ST}=window.__ex;
      return RUNS[ST.run].frames.find(r=>r.s.step===k).f.step_accel[0];
    },k),profile[0].step_accel);
    assert.deepEqual(errors,[]);
    console.log(run,JSON.stringify(result));
  } finally { await browser.close(); }
})().catch(e=>{console.error(e.message);process.exitCode=1;});
