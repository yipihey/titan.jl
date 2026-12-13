// node test/coupled_explorer.cjs URL_WITH_RUN MANAGED_H2_RUN
// Compare the time series and each probed profile to the raw run directory.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const [url,dir] = process.argv.slice(2);
const read = file => fs.readFileSync(path.join(dir,file));
const rows = file => {
  const [header,...data] = read(file).toString().trim().split("\n");
  const keys = header.split(",");
  return data.map(line=>Object.fromEntries(line.split(",").map((x,i)=>[keys[i],+x])));
};

(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    assert(await page.isVisible("#h2coupled"));
    assert(!(await page.isVisible("#h2fixed")));
    const cia = read("status.toml").toString().match(/^h2_cia = (true|false)$/m);
    const note = await page.textContent("#h2continuum");
    if (!cia) assert.match(note,/does not specify/);
    else if (cia[1] === "true") assert.match(note,/collision-induced absorption uses frequencies at the line centres/);
    else assert.match(note,/collision-induced absorption is off/);
    const data = await page.evaluate(()=>{
      const {ST,RUNS} = window.__ex;
      return RUNS[ST.run].frames.map(({f,s})=>({s,f:Object.fromEntries(
        Object.keys(f).filter(k=>k.startsWith("h2_") || ["line_heating","lte_energy_ratio"].includes(k)).map(k=>[k,Array.from(f[k])])
      )}));
    });
    const diagnostic = rows("diagnostics.csv"), budget = rows("conservation.csv");
    const raw = read("export/frames.f32"), meta = JSON.parse(read("export/frames.json"));
    assert.equal(data.length,diagnostic.length);
    assert(data.length>=2);
    let samples=0, index=0, drift=0, magnitude=0, escaped=0;
    const peakKeys = ["peak_zone","peak_rho","centre_over_peak_rho","peak_r_solar","peak_m_solar","peak_T_K"];
    const origin=data[0].s.step;
    while (budget[index]?.step<=origin) index++;
    let previous=origin, prior;
    for (const [i,{s,f}] of data.entries()) {
      assert.equal(s.step,diagnostic[i].step);
      assert.equal(s.h2_escape,diagnostic[i].h2_escape);
      assert.equal(s.h2_closure,diagnostic[i].h2_closure);
      const step = budget.find(row=>row.step===s.step);
      for (const k of ["h2_escaped_erg","h2_held_erg"])
        assert.equal(s[k],step ? step[k] : NaN);
      while (budget[index]?.step<=s.step) {
        const row=budget[index++];
        assert.equal(row.step,++previous);
        drift+=row.imbalance;
        magnitude+=Math.abs(row.imbalance);
        escaped+=Math.abs(row.h2_escaped_erg);
      }
      assert.equal(previous,s.step);
      if (previous===origin) {
        for (const k of ["cumulative_imbalance_erg","cumulative_abs_h2_erg","imbalance_per_h2"])
          assert(Number.isNaN(s[k]));
      } else {
        // Allow rounding of the inputs and each binary addition versus
        // summing decimal records and rounding once on the server.
        const eps=(previous-origin+2)*Number.EPSILON;
        assert(Math.abs(s.cumulative_imbalance_erg-drift)<=eps*magnitude);
        assert(Math.abs(s.cumulative_abs_h2_erg-escaped)<=eps*escaped);
        if (escaped) assert(Math.abs(s.imbalance_per_h2-drift/escaped)<=2*eps*magnitude/escaped);
        else assert(Number.isNaN(s.imbalance_per_h2));
      }
      const {off,n} = meta.frames[i];
      const field = k => meta.fields.findIndex(([name])=>k===name);
      const val = (k,z) => raw.readFloatLE(off+4*(field(k)*n+z));
      const rho = Array.from({length:n},(_,j)=>val("logrho",j));
      const peak = Math.max(...rho), zone = rho.indexOf(peak);
      assert.deepEqual(peakKeys.map(k=>s[k]),[zone+1,10**peak,10**(rho[0]-peak),
        10**val("logr",zone),10**val("logm",zone),10**val("logT",zone)]);
      const dt = diagnostic[i].dt_s;
      const tff = Math.sqrt(3*Math.PI/(32*6.67430e-8*10**peak));
      assert.equal(s.peak_dt_over_t_ff, s.step>0 && dt>0 ? dt/tff : NaN);
      const current = Array.from({length:n},(_,j)=>val("xH2",j));
      for (let z=0;z<n;z++) {
        const start = prior?.[z];
        const change = start>0 ? (current[z]-start)/start : NaN;
        assert.equal(f.h2_step_change[z],change);
        if (z===0) assert.equal(s.centre_h2_step_change,change);
        if (z===zone) assert.equal(s.peak_h2_step_change,change);
        assert.equal(f.line_heating[z],-val("h2_line_net",z)/10**val("logrho",z));
        assert.equal(f.lte_energy_ratio[z],10**(4*(val("logT",z)-val("logTrad",z))));
      }
      prior = current;
      for (const k of ["h2_L","h2_ortho","h2_div","h2_absorbed","h2_line_net"]) {
        const j = meta.fields.findIndex(([name])=>k===name);
        assert(j>=0);
        for (let z=0;z<n;z++) {
          assert.equal(f[k][z],raw.readFloatLE(off+4*(j*n+z)));
          samples++;
        }
      }
    }
    await page.selectOption("#field","h2_line_net");
    await page.locator("#profiles_h2 canvas").first().tap();
    const z = Number(await page.inputValue("#zone"))-1;
    const i = await page.evaluate(()=>window.__ex.ST.i);
    assert.equal(+await page.textContent("#sample"),+data[i].f.h2_line_net[z].toPrecision(9));
    for (const key of [...peakKeys,"h2_escaped_erg","imbalance_per_h2"]) {
      await page.selectOption("#ty",key);
      assert.equal(await page.isVisible("#peakNote"),peakKeys.includes(key));
    }
    assert(await page.evaluate(()=>{
      const f={xH2:[0,1,.5,NaN],logr_o:[1,2,3,4]};
      const a={f:{...f,xH2:[.5,0,.25,1]},n:4,s:{step:3}};
      const change=molecularChange(a,{step:4},f);
      return change[0]===-1 && Number.isNaN(change[1]) && change[2]===1 && Number.isNaN(change[3]) &&
        molecularChange(a,{step:5},f).every(Number.isNaN) &&
        molecularChange(a,{step:4},{...f,logr_o:[1,2,3,5]}).every(Number.isNaN);
    }));
    await page.selectOption("#ty","centre_h2_step_change");
    assert.match(await page.textContent("#chemNote"),/chemistry and transport/);
    await page.selectOption("#ty","peak_dt_over_t_ff");
    assert(await page.isVisible("#peakClockNote"));
    assert.equal(await page.evaluate(()=>densityPeak({logrho:[2,2,1]}).peak_zone),1);
    assert.equal(await page.evaluate(()=>densityPeak({logrho:[0,NaN,1]})),null);
    assert(await page.evaluate(()=>document.documentElement.scrollWidth <= innerWidth));
    const [download] = await Promise.all([page.waitForEvent("download"),page.click("#trackCSV")]);
    const [header,...records] = fs.readFileSync(await download.path(),"utf8").trim().split("\r\n");
    const names = JSON.parse("["+header+"]");
    assert.equal(records.length,data.length);
    records.forEach((row,j)=>{
      const values = row.split(",");
      for(const key of ["centre_h2_step_change","peak_h2_step_change"]) {
        const x = data[j].s[key];
        assert.equal(values[names.indexOf(key)],Number.isFinite(x)?String(x):"");
      }
      const ratio = data[j].s.peak_dt_over_t_ff;
      assert.equal(values[names.indexOf("peak_dt_over_t_ff")],Number.isFinite(ratio) ? String(ratio) : "");
      for (const key of peakKeys) assert.equal(Number(values[names.indexOf(key)]),data[j].s[key]);
    });
    assert.deepEqual(errors,[]);
    console.log(data.length,"frames,",samples,"H₂ samples,",budget.length,"step budgets");
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
