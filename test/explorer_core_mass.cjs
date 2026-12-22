// Compare the actual phone-sized viewer against independent Float64 checkpoints.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const [url,history,html] = process.argv.slice(2);
const [header, ...rows] = fs.readFileSync(history,"utf8").trim().split("\n");
const keys=header.split(",");
(async()=>{
  const browser=await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(String(e)));
    if (html) await page.route(url,route=>route.fulfill({path:html,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const view=new URL(url).searchParams.get("view");
    const track={"core-flow":"core_growth_ff","core-shift":"core_step_shift"}[view];
    if (track && await page.inputValue("#ty")!==track) {
      const detail=await page.evaluate(()=>[document.querySelector("#ty").value,
        document.querySelector("#chips").textContent.slice(0,300),
        document.querySelector("#ty").options.length,window.__ex.ST.run]);
      assert.fail(JSON.stringify({track,detail,errors}));
    }
    const samples=await page.evaluate(()=>{
      const {RUNS,ST}=window.__ex;
      const r=RUNS[ST.run];
      if (!r.scalars.includes("core_growth_ff")) throw new Error("No core history");
      return Object.fromEntries(r.frames.map(({s})=>[s.step,[s.core_step_growth,s.core_step_flow,
        s.core_step_shift,s.core_step_error,s.core_growth_ff,s.surface_step_flow,s.surface_step_shift]]));
    });
    let switches=0, rounded=0, gaps=0;
    for (const line of rows) {
      const parts=line.split(",");
      assert.equal(parts.length,keys.length);
      const {step,mass,change,flow,shift,dt,tff,growth,surface_flow,surface_shift}=
        Object.fromEntries(keys.map((key,i)=>[key,parts[i]==="" ? NaN : Number(parts[i])]));
      const [total,inflow,move,error,value,sFlow,sShift]=samples[step];
      assert.equal(sFlow,surface_flow,"surface inflow "+step);
      assert.equal(sShift,surface_shift,"surface selection "+step);
      assert.equal(total,change,"growth "+step);
      assert(Number.isFinite(error) && error>=0);
      if (shift!==0) switches++;
      if (error>0) rounded++;
      for (const [v,x] of [[inflow,flow],[move,shift]]) {
        // An estimate suppressed at one rounding bound can differ from
        // the native value by up to one further bound.
        if (v==null) assert(Math.abs(x)<=2*error && error>0);
        else assert(Math.abs(v-x)<=error,"budget "+step);
      }
      if (value==null) {assert(inflow==null); gaps++; continue;}
      const bound=-Math.log1p(-error/(mass-flow))*tff/dt;
      assert(Math.abs(value-growth)<=bound+4*Number.EPSILON*tff/dt,"rate "+step);
    }
    assert(switches>0 && rounded>0);
    assert.deepEqual(errors,[]);
    console.log({steps:rows.length,switches,rounded,gaps});
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
