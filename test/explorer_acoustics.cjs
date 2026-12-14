// node test/explorer_acoustics.cjs EXPLORER_URL acoustics.csv
// Reference comes from scripts/cloud_acoustics.py on the fixed ABN02 grid.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");

(async()=>{
  const [url,file] = process.argv.slice(2);
  const [header,...rows] = fs.readFileSync(file,"utf8").trim().split("\n");
  const keys = header.split(",");
  const browser = await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(String(e)));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const fields = ["centre_sound_s","centre_dt_over_sound","centre_dlnT_per_crossing","centre_line_step"];
    if (new URL(url).searchParams.get("view")==="line-step")
      assert.equal(await page.inputValue("#ty"),"centre_line_step");
    for (const name of fields) {
      await page.selectOption("#ty",name,{timeout:3000});
      assert.match(await page.textContent("#chemNote"),/sound speed/);
      assert(await page.isVisible("#chemNote"));
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    const [download] = await Promise.all([page.waitForEvent("download"),page.click("#trackCSV")]);
    const [columns,...lines] = fs.readFileSync(await download.path(),"utf8").trim().split("\r\n");
    const names = JSON.parse("["+columns+"]");
    const csv = new Map(lines.map(line=>{
      const row = line.split(",");
      return [Number(row[names.indexOf("step")]),fields.map(key=>row[names.indexOf(key)])];
    }));
    // The profile rounds log10(r/Rsun) in (-2,-1) and the mean velocity
    // to Float32. Mach is the same saved float in both paths. The
    // remaining arithmetic and transcendental functions use Float64.
    const tolerance = 10**(2**-24)/(1-2**-24)-1+16*Number.EPSILON;
    let count=0;
    for (const line of rows) {
      const reference = line.split(",");
      const get = key=>Number(reference[keys.indexOf(key)]);
      const step = get("step"), values = csv.get(step);
      const logR = Math.log10(get("cs_cm_s")*get("t_sound_s")/6.957e10);
      assert(logR>-2 && logR<-1 && Math.abs(get("u_face_cm_s"))>0);
      for (const [i,key] of ["t_sound_s","dt_over_sound","dlnT_per_crossing"].entries()) {
        assert.notEqual(values[i],"");
        const x = get(key);
        assert(Math.abs(Number(values[i])-x)<=Math.abs(x)*tolerance,fields[i]+" step "+step);
        count++;
      }
      // The loss and Mach number are shared Float32 samples. Density
      // is reconstructed from a rounded log and velocity enters twice.
      const logRho = Math.log10(get("rho"));
      const bound = 10**(Math.abs(logRho)*2**-24)/(1-2**-24)**2 - 1 + 16*Number.EPSILON;
      const loss = get("line_loss_erg_g_s")*get("dt_s")/get("cs_cm_s")**2;
      assert.notEqual(values[3],"");
      assert(Math.abs(Number(values[3])-loss)<=Math.abs(loss)*bound,"central line loss step "+step);
      count++;
    }
    assert(count>0);
    assert(await page.evaluate(()=>{
      const s={step:2,time_s:4,dt_s:2,T_c:1}, f={u:[-1],cv_mach:[1],logr_o:[-1]};
      const p={s:{step:1,time_s:2,T_c:2},f};
      const value=(q=p,z=s,h=f)=>acousticSample(q,z,h);
      const gap=r=>Number.isNaN(r.centre_dlnT_per_crossing);
      return value().centre_dlnT_per_crossing<0 &&
        Number.isNaN(value().centre_line_step) &&
        Number.isNaN(acousticSample(p,{...s,step:0},f,-1).centre_line_step) &&
        acousticSample(p,s,f,1).centre_line_step<0 &&
        acousticSample(p,s,f,0).centre_line_step===0 &&
        gap(value(null)) && gap(value(p,{...s,step:3})) && gap(value(p,{...s,dt_s:1})) &&
        gap(value(p,s,{...f,logr_o:[-2]})) &&
        ["u","cv_mach"].every(k=>Object.values(value(p,s,{...f,[k]:[0]})).every(Number.isNaN));
    }));
    assert.deepEqual(errors,[]);
    console.log("Verified",count,"acoustic measurements, missing data and narrow screen");
  } finally { await browser.close(); }
})().catch(error=>{ console.error(error); process.exitCode=1; });
