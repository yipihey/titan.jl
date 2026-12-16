// Verify fixed enclosed mass sampling on phone and desktop against profile values.
// Pass an optional native motion table for a specific refined cloud run.
const assert=require("node:assert/strict");
const {chromium}=require("playwright");
const {download,read}=require("./explorer_numeric_csv.cjs");
const [url,table,parts,lwTable,ionsTable]=process.argv.slice(2);
async function check(browser,width) {
  const page=await browser.newPage({viewport:{width,height:840},isMobile:width<500,hasTouch:width<500});
  const errors=[];
  page.on("pageerror",e=>errors.push(String(e)));
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready,null,{timeout:15000});
  assert(await page.isVisible("#massControl"));
  await page.selectOption("#tx","step");
  await page.selectOption("#field","logT");
  await page.fill("#zone","2");
  await page.fill("#massTarget","-1");
  assert(await page.isDisabled("#trackMass"));
  await page.fill("#massTarget","");
  await page.click("#trackMass");
  const {expected,target}=await page.evaluate(()=>{
    const {RUNS,ST}=window.__ex, frames=RUNS[ST.run].frames;
    const target=10**frames[ST.i].f.logm[1];
    const expected=frames.map(({f,s})=>{
      const k=f.logm_o.findIndex(m=>10**m>=target);
      if(k<0) return null;
      const r=k ? 10**f.logr_o[k-1] : 0, m=k ? 10**f.logm_o[k-1] : 0;
      const frac=(target-m)/(10**f.logm_o[k]-m);
      const radius=Math.cbrt(r**3+frac*((10**f.logr_o[k])**3-r**3));
      return {step:s.step,zone:k+1,T:f.logT[k],radius};
    });
    return {expected,target};
  });
  await page.fill("#zone","1");
  await page.evaluate(()=>window.__ex.seek(0));
  const history=await download(page,"#trackCSV");
  assert.equal(history.length,expected.length);
  const zones=new Set();
  for(const [i,r] of history.entries()) {
    assert.equal(r.target_mass_Msun,target);
    if (!expected[i]) {assert(Number.isNaN(r.mass_logT)); continue;}
    const {step,zone,T,radius}=expected[i];
    assert.equal(r.step,step);
    assert.equal(r.containing_zone,zone);
    assert.equal(r.mass_logT,T);
    assert(Math.abs(r.mass_radius_Rsun/radius-1)<2e-14);
    zones.add(zone);
  }
  await page.fill("#massTarget","1e20");
  await page.click("#trackMass");
  assert((await download(page,"#trackCSV")).every(r=>Number.isNaN(r.mass_logT)&&Number.isNaN(r.containing_zone)));
  await page.click("#trackZone");
  assert((await download(page,"#trackCSV")).every(r=>Number.isFinite(r.zone_1_logT)));
  if (table) {
    const native=read(table).filter(r=>r.parts===+parts && r.elapsed>0);
    await page.selectOption("#field","u_outer");
    await page.fill("#massTarget",String(native[0].mass_solar));
    await page.click("#trackMass");
    const tracks=await download(page,"#trackCSV");
    assert.equal(native.length,tracks.length);
    for(const [i,r] of tracks.entries()) {
      const q=native[i];
      assert.equal(r.step,q.step);
      assert.equal(r.containing_zone,1);
      assert(Math.abs(r.mass_radius_Rsun*6.957e10/q.radius-1)<1e-6);
      assert(Math.abs(r.mass_u_outer*1e5/q.velocity-1)<1e-6);
    }
    assert(await page.evaluate(()=>document.getElementById("track")._map.xs.every(Number.isFinite)));
    if (lwTable) {
      const steps=read(lwTable).filter(r=>r.parts===+parts);
      for (const [key,column] of [["mix_lw_score","lw"],["lw_direct_max","direct"],
          ["lw_cold_lag","valid_held"],["lw_absorption_lag","absorption"]]) {
        await page.selectOption("#ty",key);
        const exported=await download(page,"#trackCSV");
        assert.equal(exported.length,steps.length);
        for (const [i,row] of exported.entries()) {
          assert.equal(row.step,steps[i].step);
          assert.equal(row[key],steps[i][column]);
        }
      }
    }
  }
  if (ionsTable) {
    const chemistry=read(ionsTable);
    for (const name of ["trace","charge"]) {
      const key="central_omitted_"+name;
      await page.selectOption("#ty",key,{timeout:3000});
      const exported=await download(page,"#trackCSV");
      const centre=chemistry.filter(r=>r.shell===1);
      assert.equal(centre.length,exported.length);
      for (const [i,r] of centre.entries()) {
        assert.equal(exported[i].step,r.step);
        assert.equal(exported[i][key],r[name]);
      }
    }
    await page.selectOption("#field","omitted_charge",{timeout:3000});
    for (const [i,s] of expected.entries()) {
      if (i%8===0) await page.waitForTimeout(1000);
      await page.evaluate(i=>window.__ex.seek(i),i);
      const profile=await download(page,"#profileCSV");
      const native=chemistry.filter(r=>r.step===s.step);
      assert.equal(native.length,profile.length);
      for (const r of native) {
        for (const key of ["trace","charge"])
          assert.equal(profile[r.shell-1]["omitted_"+key],Math.fround(r[key]));
      }
    }
  }
  assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
  assert.deepEqual(errors,[]);
  console.log({width,count:expected.length,zones:zones.size,native:!!table});
  await page.close();
}
(async()=>{
  const browser=await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {for (const width of [375,1200]) await check(browser,width);}
  finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
