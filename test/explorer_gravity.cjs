// Run on the Run 110 archive. Face j is the outer face of zone j-1.
const assert=require("node:assert/strict");
const fs=require("node:fs");
const {chromium}=require("playwright");
const {read,download}=require("./explorer_numeric_csv.cjs");
const [url,csv,html]=process.argv.slice(2);
(async()=>{
  const browser=await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>{errors.push(e.message);console.error(e.message)});
    if(html) await page.route("**/*", route=>route.request().resourceType()==="document"
      ? route.fulfill({contentType:"text/html",body:fs.readFileSync(html)}) : route.continue());
    await page.goto(url+"?run=run110&view=gravity-deficit&step=7114&zone=144");
    await page.waitForFunction(()=>window.__ready,null,{timeout:90000});
    console.log("selected",await page.inputValue("#field"),await page.inputValue("#zone"));
    assert.equal(await page.inputValue("#field"),"gravity_deficit_est");
    assert.equal(await page.inputValue("#zone"),"144");
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    const ref=read(csv).filter(r=>r.step===7114);
    assert.equal(ref.length,6);
    const rows=await download(page,"#profileCSV");
    assert.equal(rows.length,209);
    for(const r of ref){
      const f=rows[r.face-2],s=rows[r.face-1];
      assert.equal(f.step,r.step);
      const volume=4*Math.PI/3*(6.957e10**3)*(10**(3*s.logr_o)-10**(3*f.logr_o));
      const mass=volume*10**s.logrho;
      const gravity=s.gravity_work_est*3.828e33/mass;
      const kinetic=s.kinetic_adv_est*3.828e33/mass;
      console.log(r.face,f.gravity_deficit_est,100*r.gap,f.freefall_deficit,gravity,r.gravity,kinetic,r.kinetic);
      // Display-level checks for this fixture (Float32 log radii and density).
      assert(Math.abs(f.gravity_deficit_est-100*r.gap)<.001);
      assert(Math.abs(gravity/r.gravity-1)<.001);
      assert(Math.abs(kinetic/r.kinetic-1)<.001);
      if (r.face===145) assert(Math.abs(f.freefall_deficit-23.220422334)<.001);
      assert.equal(f.inflow_outer_est,s.inflow_inner_est);
    }
    assert(Number.isNaN(rows[208].gravity_deficit_est));
    assert(Number.isNaN(rows[0].freefall_deficit));
    const drain=read(require("node:path").join(require("node:path").dirname(csv),"drain.csv")).filter(r=>r.step===7114);
    assert.equal(drain.length,6);
    for(const r of drain){
      const ratio=rows[r.zone-1].mechanical_drain_est;
      console.log("drain",r.zone,ratio,r.drain);
      assert(Math.abs(ratio/r.drain-1)<.001);
    }
    const fixture=read(require("node:path").join(require("node:path").dirname(csv),"momentum_compare.csv"));
    function checkMomentum(data,step){
      const samples=fixture.filter(r=>r.step===step);
      assert.equal(samples.length,7);
      for(const r of samples){
        const f=data[r.zone-1], prev=data[r.zone-2];
        assert.equal(f.step,step);
        const mass=4*Math.PI/3*6.957e10**3*(10**(3*f.logr_o)-10**(3*prev.logr_o))*10**f.logrho;
        const limited=f.limited_kinetic_est*3.828e33/mass;
        console.log("limited",step,r.zone,limited,r.limited_kinetic,f.limited_drain_est,r.limited_drain);
        assert(Math.abs(f.limited_drain_est/r.limited_drain-1)<.001);
        assert(Math.abs(f.mechanical_drain_est/r.drain-1)<.001);
        // Check the arithmetic with identical frame inputs, then measure
        // compression error against the larger kinetic heating scale.
        assert(Math.abs(limited-r.limited_frame)<1e-6*Math.max(1,r.limited_frame));
        assert(Math.abs(limited-r.limited_kinetic)<.001*Math.max(r.kinetic,r.limited_kinetic));
      }
    }
    checkMomentum(rows,7114);
    await page.goto(url+"?run=run110&view=mechanical-drain&step=7190&zone=145");
    await page.waitForFunction(()=>window.__ready,null,{timeout:90000});
    assert.equal(await page.inputValue("#field"),"mechanical_drain_est");
    checkMomentum(await download(page,"#profileCSV"),7190);
    assert.equal(await page.inputValue("#zone"),"145");
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    assert.deepEqual(errors,[]);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1});
