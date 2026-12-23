// Compare moving surface mass terms to archived Float64 checkpoint differences.
const assert=require("node:assert/strict");
const fs=require("node:fs");
const {chromium}=require("playwright");
const {read}=require("./explorer_numeric_csv.cjs");
const [base,path,html]=process.argv.slice(2);
(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const rows=read(path);
    for (const run of [106,107,108]) {
      const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
      const errors=[];
      page.on("pageerror",e=>errors.push(e.message));
      if (html) await page.route("**/*",route=>route.request().resourceType()==="document"
        ? route.fulfill({contentType:"text/html",body:fs.readFileSync(html)}) : route.continue());
      await page.goto(base+"?run=run"+run+"&step=632");
      await page.waitForFunction(()=>window.__ready);
      const data=await page.evaluate(()=>{
        const {RUNS,ST}=window.__ex;
        return Object.fromEntries(RUNS[ST.run].frames.filter(({s})=>s.step>=621 && s.step<=634)
          .map(({s})=>[s.step,[s.surface_step_flow,s.surface_step_shift,s.surface_step_error,
              s.surface_split_error,s.surface_start_step]]));
      });
      let checked=0;
      for (const r of rows.filter(r=>r.run===run && r.step>620)) {
        const [flow,shift,error,sum,start]=data[r.step];
        if (!Number.isFinite(r.flow)) {
          assert.ok(!Number.isFinite(flow));
          continue;
        }
        assert.ok(Number.isFinite(error) && error>=0 && sum>=error);
        const tol=error+4*Number.EPSILON*r.surface_mass;
        assert.ok(Math.abs(flow-r.flow)<=tol && Math.abs(shift-r.shift)<=tol,"step "+r.step);
        if (run===108 && r.step>=632) {
          assert.equal(start,629);
          assert.ok(sum>0);
          if (r.step===632) assert.ok(error>0 && flow>0 && shift<0);
        }
        checked++;
      }
      assert.deepEqual(errors,[]);
      assert.ok(checked>0);
      console.log(run,checked,data[632]);
      await page.close();
    }
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
