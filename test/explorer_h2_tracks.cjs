// node test/explorer_h2_tracks.cjs URL central.csv peak.csv [convection.csv]
// Compare against two histories from scripts/cloud_chemistry.py.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");

function rows(path) {
  const [head,...body] = fs.readFileSync(path,"utf8").trim().split("\n");
  const keys = head.split(",");
  return body.map(line=>Object.fromEntries(line.split(",").map((x,i)=>[keys[i],Number(x)])));
}

(async()=>{
  const [url,central,peak,convection] = process.argv.slice(2);
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    if (new URL(url).searchParams.get("view")==="h2-net") {
      assert.equal(await page.inputValue("#ty"),"centre_h2_net_fraction");
      assert.match(await page.textContent("#chemNote"),/six channels/);
    }
    const [download] = await Promise.all([page.waitForEvent("download"),page.click("#trackCSV")]);
    const [header,...records] = fs.readFileSync(await download.path(),"utf8").trim().split("\r\n");
    const names = JSON.parse("["+header+"]");
    const values = new Map(records.map(line=>{
      const cells = line.split(",");
      return [Number(cells[names.indexOf("step")]),cells];
    }));
    let count = 0;
    for (const [site,path] of [["centre",central],["peak",peak]]) {
      const samples = rows(path);
      for (const field of ["xH2","neutral_over_hm","neutral_over_net","nH_tot","dt_over_chem","h2_net_fraction"]) {
        const key = site+"_"+field;
        const col = names.indexOf(key);
        assert(col>=0,key);
        await page.selectOption("#ty",key);
        assert(await page.isVisible("#chemNote"));
        assert.equal(await page.isVisible("#peakNote"),site==="peak");
        for (const s of samples) {
          const row = values.get(s.step);
          if (site==="peak") assert.equal(Number(row[names.indexOf("peak_zone")]),s.zone);
          if (field==="nH_tot" || field==="dt_over_chem") {
            // For these samples |log10 ρ| < 32, |log10 X_H| < 1 and
            // |log10 X_D| < 8. Bound the roundoff of the two log factors
            // and the Float32 molecular fraction. Both use the same saved rate.
            const bound = 10 ** (2**-20 + 2**-22) / (1-2**-24) - 1;
            assert.notEqual(row[col],"");
            assert(Math.abs(Number(row[col])/s[field]-1) <= bound, key+" step "+s.step);
            count++;
            continue;
          }
          const scale = [s.hm,s.ion,s.neutral,s.electron,s.lw,s.hd].reduce((sum,x)=>sum+Math.abs(x),0);
          const expected = field==="h2_net_fraction" ? (scale>0 ? s.net/scale : NaN) :
            field==="xH2" ? Math.fround(s.xH2) :
            field==="neutral_over_hm" ? (s.hm>0 && s.neutral>0 ? s.neutral/s.hm : NaN) :
            s.net!==0 ? s.neutral/s.net : NaN;
          assert.equal(row[col],Number.isFinite(expected)?String(expected):"",key+" step "+s.step);
          count++;
        }
      }
    }
    assert(count>0);
    if (convection) {
      const snapshots = rows(convection);
      const steps = new Set(snapshots.map(v=>v.step));
      assert(steps.size>0);
      for (const site of ["centre","peak"]) {
        for (const field of ["cv_heat","line_heating","lte_energy_ratio"]) {
          const key = site+"_"+field, col = names.indexOf(key);
          assert(col>=0,key);
          await page.selectOption("#ty",key);
          assert(await page.isVisible("#chemNote"));
          assert.equal(await page.isVisible("#peakNote"),site==="peak");
          for (const step of steps) {
            const row = values.get(step);
            const zone = site==="centre" ? 1 : Number(row[names.indexOf("peak_zone")]);
            const ref = snapshots.find(v=>v.step===step && v.zone===zone);
            assert(ref,key+" step "+step);
            assert.notEqual(row[col],"");
            // Apply the same Float32 storage rounding to the independent
            // endpoint replay before exponentiating or changing units.
            const log = v=>Math.fround(Math.log10(v));
            const expected = field==="cv_heat" ? Math.fround(ref.conv_erg_g_s) :
              field==="line_heating" ? -Math.fround(ref.h2_loss_erg_g_s*ref.rho)/10**log(ref.rho) :
              10**(4*(log(ref.T_K)-log(ref.Trad_K)));
            assert.equal(Number(row[col]),expected,key+" step "+step);
            count++;
          }
        }
      }
    }
    assert(await page.evaluate(()=>{
      const f = {h2_rate_neutral:[-1,1,1],h2_rate_hm:[2,-2,0],h2_rate_net:[-2,0,-0.5]};
      const at = (den,i)=>profileAt(f,["h2_rate_neutral","h2_rate_"+den],i);
      return [0,1,2].every(i=>Number.isNaN(at("hm",i))) && at("net",0)===0.5 &&
             Number.isNaN(at("net",1)) && at("net",2)===-2 && Number.isNaN(at("net",NaN));
    }));
    assert(await page.evaluate(()=>{
      const at = (step,n,x,r)=>chemistryStep({step,dt_s:2},n,x,r);
      return at(1,8,0.5,-4)===4 && at(1,8,0.5,0)===0 &&
        [at(0,8,0.5,2), at(1,8,0,2), at(1,NaN,0.5,2),
         at(1,8,0.5,NaN), hydrogenDensity(-15,-1,NaN)].every(Number.isNaN);
    }));
    assert(await page.evaluate(()=>{
      const f = Object.fromEntries(h2Channels.map(k=>[k,[0]]));
      f.h2_rate_net = [0];
      if (!Number.isNaN(netFraction(f,0))) return false;
      f.h2_rate_hd[0] = -4;
      f.h2_rate_neutral[0] = 4;
      if (netFraction(f,0)!==0) return false;
      f.h2_rate_net[0] = -1;
      if (netFraction(f,0)!==-1/8) return false;
      delete f.h2_rate_lw;
      return Number.isNaN(netFraction(f,0));
    }));
    assert.equal(values.get(0)[names.indexOf("centre_dt_over_chem")],"");
    await page.selectOption("#ty","T_c");
    assert(!await page.isVisible("#chemNote"));
    assert(await page.evaluate(()=>document.documentElement.scrollWidth <= innerWidth));
    assert.deepEqual(errors,[]);
    console.log(count,"recorded profile history values matched");
  } finally { await browser.close() }
})().catch(e=>{console.error(e);process.exitCode=1});
