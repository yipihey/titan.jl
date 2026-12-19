// node test/explorer_buoyancy.cjs RUN PRESSURE_CSV FRAME_HISTORY_CSV STEP
// Use the real local profile files without publishing a test run.
const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const fs=require("node:fs"), path=require("node:path");
const [root,pressure,history,step]=process.argv.slice(2);
function rows(filename) {
  const [header,...lines]=fs.readFileSync(filename,"utf8").trim().split(/\r?\n/);
  const keys=header.split(",");
  return lines.map(line=>Object.fromEntries(line.split(",").map((v,i)=>[keys[i],v===""?null:+v])));
}
const points=rows(pressure), series=rows(history);
const face=points[0].face;
const folder=path.join(root,"export");
const count=JSON.parse(fs.readFileSync(path.join(folder,"frames.json"))).frames.length;
assert.equal(series.length,count);

(async()=>{
  const browser=await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1",
    "--disable-background-networking","--js-flags=--single-threaded"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    await page.route("**/*",route=>{
      const {pathname}=new URL(route.request().url());
      if (pathname==="/") return route.fulfill({path:path.join(__dirname,"../explorer/index.html"),contentType:"text/html"});
      if (pathname==="/data/runs.json") return route.fulfill({json:{runs:[
        {name:"cloud",version:1,regular_sphere:true,frames:count,perf:false}
      ]}});
      for (const file of ["frames.json","frames.f32"])
        if (pathname==="/data/cloud/"+file) return route.fulfill({path:path.join(folder,file)});
      return route.abort();
    });
    await page.goto(`http://titan.test/?run=cloud&view=convection&field=parcel_n&step=${step}&zone=${face}`);
    await page.waitForFunction(()=>window.__ready);
    assert.deepEqual(errors,[]);
    const result=await page.evaluate(({points,series,face})=>{
      const {ST,RUNS,PANELS}=window.__ex;
      const run=RUNS[ST.run], i=face-1;
      const panel=PANELS.findIndex(p=>p.c[0][0]==="parcel_n");
      if (run.err) throw Error(run.err);
      const gaps=buoyancyCriteria({logrho:[-20,-20,-19],logT:[2,2,NaN],
        parcel_drive:[1,1,1],parcel_speed:[0,1,1],parcel_renewal:[0,1,1],dr_cm:[1,NaN,1]});
      if (![...gaps.parcel_n,...gaps.parcel_gas_n].every(Number.isNaN))
        throw Error("Unresolved gradients or missing widths must leave gaps");
      const values=document.getElementById("profileValue"+panel);
      if (!PANELS[panel].face || !values.getClientRects().length) throw Error("Missing face readout");
      for (const [index,{s,f}] of run.frames.entries()) {
        const h=series[index];
        if (s.step!==h.step || s.time_s!==h.time_s || h.face!==face) throw Error("Wrong frame");
        const gas=f.parcel_gas_n[i];
        if (Math.abs(h.fixed_gas)<=h.fixed_gas_rounding ? !Number.isNaN(gas) : gas!==h.fixed_gas)
          throw Error("Gas comparison at "+s.step);
        if (!Number.isNaN(f.parcel_n.at(-1)) || !Number.isNaN(f.parcel_gas_n.at(-1)))
          throw Error("No exterior shell at surface");
      }
      for (const r of points) {
        const {f}=run.frames[r.step];
        const n=f.parcel_n[i];
        if (r.native===null) {
          if (!Number.isNaN(n)) throw Error("Expected gap at rest");
          continue;
        }
        // The independent reconstruction uses exact radii and speed.
        // Bound them using the Float32 log-radius and speed intervals.
        const radius=(k,sign)=>R_SUN_CM*10**(f.logr_o[k]+sign*halfSpacing(f.logr_o[k]));
        const w=f.parcel_speed[i], rate=f.parcel_renewal[i];
        const bound=sign=>Math.abs(f.parcel_drive[i])*rate*(radius(i+1,sign)-radius(i-1,-sign))/
          (2*(w-sign*halfSpacing(w)));
        if (!(Math.sign(n)===Math.sign(r.native) && bound(-1)<=Math.abs(r.native) && Math.abs(r.native)<=bound(1)))
          throw Error("Reconstructed numerator at "+r.step);
        if (!(bound(-1)<=Math.abs(n) && Math.abs(n)<=bound(1))) throw Error("Face scale at "+r.step);
      }
      const frame=run.frames[ST.i];
      return {step:frame.s.step,readout:values.textContent,n:frame.f.parcel_n[i],gas:frame.f.parcel_gas_n[i]};
    },{points,series,face});
    assert.equal(result.step,+step);
    assert.equal(await page.inputValue("#field"),"parcel_n");
    assert.ok(result.n>0 && result.gas<0);
    assert.ok(result.readout.includes(String(face)));
    console.log(count,result);
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
