// node test/explorer_enthalpy.cjs URL_WITH_RUN FACE_CSV [CANDIDATE_HTML] [TRAVEL_CSV]
// FACE_CSV is from scripts/cloud_enthalpy.py or test/check_cloud_face_response.py.
const {chromium} = require("playwright");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const [url, path, candidate, travelPath] = process.argv.slice(2);
const lines = fs.readFileSync(path,"utf8").trim().split(/\r?\n/);
const names = lines.shift().split(",");
const records = lines.map(line=>Object.fromEntries(line.split(",").map((v,i)=>[names[i],v===""?null:+v])));
const {face,step} = records[0];
const target = new URL(url);
const selected = target.searchParams.get("field") || "parcel_over_thermal";
for (const [k,v] of Object.entries({view:"convection",zone:face,step})) target.searchParams.set(k,v);

(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(e.message));
    if (candidate) await page.route(target.href,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(target.href);
    await page.waitForFunction(()=>window.__ready);
    assert.deepEqual(errors,[]);
    assert.equal(await page.inputValue("#field"),selected);
    assert.equal(+await page.inputValue("#zone"),face);
    const data = await page.evaluate(({i,steps})=>{
      const {RUNS,ST}=window.__ex;
      const frames = RUNS[ST.run].frames;
      const f = frames[ST.i].f;
      const radius = "r "+fmt(10**f.logr_o[i])+" R☉";
      const panels = PANELS.map((p,k)=>[p,k]).filter(([p])=>p.c[0][0].startsWith("parcel_") && f[p.c[0][0]]);
      const labels = panels.map(([p,k])=>[p.c[0][0],p.face,document.querySelector("#profileValue"+k).textContent.includes(radius)]);
      const measurements = frames.filter(fr=>steps.includes(fr.s.step)).map(({s,f})=>({
        step:s.step,ratio:f.parcel_over_thermal[i],jump:f.parcel_dT_K[i],cool:f.parcel_to_cooler[i],
        direction:f.parcel_to_cooler.every((value,j)=>{
          const sign=Math.sign(f.logT[j]-f.logT[j+1]);
          return sign && Number.isFinite(f.parcel_flux[j]) ?
            value===sign*f.parcel_flux[j] : Number.isNaN(value);
        }),
        expected:10**f.logT[i]-10**f.logT[i+1],
        logScale:Math.max(...[i,i+1].map(j=>Math.abs(f.logT[j])+Math.abs(f.logrho[j]))),
        surface:[f.parcel_over_thermal,f.parcel_dT_K].every(a=>Number.isNaN(a.at(-1))),
        gaps:f.parcel_speed.every((v,j)=>v>0 || Number.isNaN(f.parcel_over_thermal[j]))
      }));
      const travel = frames.map(fr=>[fr.s.step,fr.f.parcel_crossings?.[i]]);
      return {current:frames[ST.i].s.step,labels,measurements,travel};
    },{i:face-1,steps:records.map(r=>r.step)});
    assert.equal(data.current,step);
    assert(data.labels.length>=5);
    for(const [key,outer,correct] of data.labels) assert(outer && correct,key);
    assert.equal(data.measurements.length,records.length);
    for(const [i,m] of data.measurements.entries()){
      const r=records[i];
      assert.equal(m.step,r.step);
      assert.equal(m.jump,m.expected);
      assert(m.surface && m.gaps && m.direction);
      if(r.over_thermal===null) continue;
      // Neighbouring luminosities bound the independent power estimate.
      // Two log inputs, flux and speed are separately rounded to Float32.
      const round = Math.expm1((Math.LN10*m.logScale+2)*2**-23);
      const relative = r.error_erg_s/Math.abs(r.power_erg_s);
      if(m.jump!==0){
        // The older enthalpy CSV only supplies a flux. The response
        // CSV also provides independent checkpoint temperatures.
        const jump = "inner_K" in r ? r.inner_K-r.outer_K : m.jump;
        const expected = r.flux*Math.sign(jump);
        assert(Math.abs(m.cool/expected-1)<=relative+(1+relative)*2**-23,JSON.stringify({m,r}));
      }
      assert(Math.abs(m.ratio/r.over_thermal-1)<=relative+(1+relative)*round,JSON.stringify({m,r}));
    }
    const first=data.measurements[0];
    const samples = {parcel_over_thermal:first.ratio,parcel_dT_K:first.jump,parcel_to_cooler:first.cool};
    if(travelPath){
      const checks=fs.readFileSync(travelPath,"utf8").trim().split(/\r?\n/).slice(1);
      assert.equal(data.travel.length,checks.length);
      for(const [i,line] of checks.entries()){
        const [step,zone,,expected] = line.split(",").map(Number);
        const [k,actual] = data.travel[i];
        assert.equal(k,step);
        assert.equal(zone,face);
        // The independent reader uses a compensated sum. This estimate
        // allows one rounded addition for each term in the browser.
        assert(Number.isFinite(actual) && Math.abs(actual-expected)<=(i+1)*Number.EPSILON*expected);
      }
      samples.parcel_crossings = data.travel.find(([k])=>k===step)[1];
      assert(await page.evaluate(()=>{
        const f={logr_o:[1,2],parcel_renewal:[2,0],parcel_crossings:[0,NaN]};
        const prev = {n:2,f,s:{step:1,time_s:1}};
        const s = {step:2,time_s:2,dt_s:1};
        return turbulentTravel(prev,s,f)[0]===2 &&
          [[{...s,step:3},f],[{...s,dt_s:2},f],[s,{...f,logr_o:[1,3]}],
           [s,{...f,parcel_renewal:[NaN,0]}]].every(([x,y])=>turbulentTravel(prev,x,y).every(Number.isNaN));
      }));
    }
    assert.equal(+await page.textContent("#sample"),+samples[selected].toPrecision(9));
    const pending=page.waitForEvent("download");
    await page.tap("#profileCSV");
    const rows=fs.readFileSync(await (await pending).path(),"utf8").trimEnd().split(/\r?\n/);
    const header=rows.shift().replaceAll('"',"").split(",");
    for(const [field,v] of Object.entries(samples)){
      const j=header.indexOf(field);
      assert.equal(+rows[face-1].split(",")[j],v);
      assert.equal(rows.at(-1).split(",")[j],"");
    }
    await page.tap("#trackZone");
    assert.equal(await page.inputValue("#ty"),"@zone");
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    assert.deepEqual(errors,[]);
    console.log("Verified mobile face coordinates, samples, track selection and CSV",data.labels.length,records.length,first);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
