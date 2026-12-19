// Phone-size comparison of instantaneous work estimates, probes and exports.
const assert=require("node:assert/strict");
const {chromium}=require("playwright");
const {read,download}=require("./explorer_numeric_csv.cjs");
const [url,expected,table,stages]=process.argv.slice(2);
(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    page.setDefaultTimeout(18000);
    await page.goto(url+"?run=run104&view=gas-work&step=2191&zone=32");
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#field"),"gravity_work_est");
    assert.equal(await page.inputValue("#zone"),"32");
    assert.match(await page.textContent("#definition"),/binding power/);
    const card=page.locator(".prof").filter({hasText:"Estimated gas work by shell"});
    assert(await card.locator("canvas").isVisible());
    const result=await page.evaluate(({faces,shell,accepted})=>{
      const {RUNS,ST}=window.__ex;
      const frames=RUNS[ST.run].frames;
      const index=new Map(frames.map(fr=>[fr.s.step,fr.f]));
      const current=frames[ST.i];
      if (current.s.step!==2191 || document.documentElement.scrollWidth>innerWidth)
        throw Error("Wrong frame or horizontal overflow");
      const f=current.f;
      let maxAbs=0,maxRel=0,maxCompression=0;
      // Three significant digits require < half a unit at the largest
      // three-digit mantissa. This checks the sample, not general accuracy.
      for (const {step,shell:k,gravity} of faces) {
        const p=index.get(step).gravity_work_est[k-1];
        const err=Math.abs(p-gravity);
        if (!(err<0.0005*Math.abs(gravity))) throw Error("Work mismatch at "+step+"/"+k);
        maxAbs=Math.max(err,maxAbs);
        maxRel=Math.max(err/Math.abs(gravity),maxRel);
      }
      let maxKinetic=0, maxStageError=0;
      for (const {step,shell:k,compression,face_density_kinetic} of shell) {
        const p=index.get(step).compression_est[k-1];
        const err=Math.abs(p-compression);
        if (!(err<0.0005*Math.abs(compression))) throw Error("Compression mismatch at "+step);
        maxCompression=Math.max(maxCompression,err);
        const kinetic=index.get(step).kinetic_adv_est[k-1];
        const diff=Math.abs(kinetic-face_density_kinetic);
        if (!(diff<0.0005*Math.abs(face_density_kinetic))) throw Error("Kinetic mismatch at "+step);
        maxKinetic=Math.max(maxKinetic,diff);
      }
      // Only the BDF evaluation uses the exact velocities at a saved endpoint.
      for (const {i,k,kin_adv} of accepted) {
        const p=index.get(2184+i).kinetic_adv_est[k-1];
        const relative=Math.abs(p*3.828e33/kin_adv-1);
        if (!(relative<0.0005)) throw Error("Native kinetic mismatch at "+i+"/"+k+": "+relative);
        maxStageError=Math.max(maxStageError,relative);
      }
      const core={rho:0};
      // A uniform sphere with face radii R, 2R and 3R. At R the
      // binding release is 3/2 times the gravitational work, and
      // the central shell receives 1/8 of the difference.
      for (const sign of [-1,1]) {
        const test={logr_o:[0,Math.log10(2),Math.log10(3)],logrho:[-7,-7,-7],
          u_outer_est:[sign,2*sign,3*sign],u_outer_width:[0,0,0],
          u:[0.5*sign,1.5*sign,2.5*sign],cv_mach:[0.5,1.5,2.5]};
        const power=shellWork(test,core);
        const mass=4*Math.PI/3*R_SUN_CM**3*1e-7;
        const expected=-sign*1e5*G_CGS*mass**2/(4*R_SUN_CM**2*3.828e33);
        if (Math.abs(power.gravity_work_est[0]/expected-1)>32*Number.EPSILON ||
            !(sign*power.compression_est[0]<0))
          throw Error("Uniform sphere work mismatch");
        // Homologous flow has no midpoint advection defect in zone 2.
        // The two donor excess fluxes are in the ratio 1 to 8.
        const excess=-sign*7*4*Math.PI*R_SUN_CM**2*1e-7*1e15/(8*3.828e33);
        if (!(Math.abs(power.kinetic_adv_est[1]/excess-1)<32*Number.EPSILON) ||
            Number.isFinite(power.kinetic_adv_est[2]))
          throw Error("Uniform sphere kinetic mismatch");
        if (sign<0 && !(Math.abs(centralWork(test,core).centre_gravity_drain+
                                  power.gravity_work_est[0]/power.compression_est[0])<32*Number.EPSILON))
          throw Error("Central pressure comparison failed");
      }
      const missing={...f,u_outer_width:f.u_outer_width.slice()};
      missing.u_outer_width[31]=Math.abs(f.u_outer_est[31]);
      const gap=shellWork(missing,core);
      if (gap.gravity_work_est.slice(31,33).some(Number.isFinite) ||
          gap.kinetic_adv_est.slice(31,33).some(Number.isFinite) ||
          gap.compression_est.slice(31,33).some(Number.isFinite) ||
          f.gravity_work_est.slice(Math.max(...faces.map(x=>x.shell))).some(Number.isFinite))
        throw Error("Expected a gap");
      return {count:faces.length,maxAbs,maxRel,maxCompression,maxKinetic,maxStageError,
              stages:accepted.length,kinetic:f.kinetic_adv_est[31],
              gravity:f.gravity_work_est[31],compression:f.compression_est[31]};
    },{faces:read(expected),shell:read(table),accepted:stages ? read(stages).filter(r=>r.j===2) : []});
    assert.equal(result.count,15*73);
    if (stages) assert.equal(result.stages,45);
    const row=(await download(page,"#profileCSV"))[31];
    assert.equal(row.gravity_work_est,result.gravity);
    assert.equal(row.compression_est,result.compression);
    assert.equal(row.kinetic_adv_est,result.kinetic);
    await page.click("#trackZone");
    const history=await download(page,"#trackCSV");
    assert.equal(history.find(r=>r.step===2191).zone_32_gravity_work_est,result.gravity);
    await page.selectOption("#field","kinetic_adv_est");
    await page.click("#trackZone");
    const kineticHistory=await download(page,"#trackCSV");
    assert.equal(kineticHistory.find(r=>r.step===2191).zone_32_kinetic_adv_est,result.kinetic);
    await page.evaluate(()=>window.__ex.refresh());
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.evaluate(()=>{
      const {RUNS,ST}=window.__ex;
      return RUNS[ST.run].frames.find(fr=>fr.s.step===2191).f.gravity_work_est[31];
    }),result.gravity);
    await page.goto(url+"?run=run104&view=forces&step=2191&zone=32");
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#field"),"pressure_support");
    assert.equal(await page.inputValue("#zone"),"32");
    assert.deepEqual(errors,[]);
    console.log(JSON.stringify(result));
  } finally { await browser.close(); }
})().catch(e=>{console.error(e.message);process.exitCode=1;});
