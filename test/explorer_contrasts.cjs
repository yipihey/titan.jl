// Run with a two-run explorer URL, the pressure trace, and optional run IDs.
const fs = require("node:fs");
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const [url,file,parent="run1",child="run2",trial] = process.argv.slice(2);
const [header,...rows] = fs.readFileSync(file,"utf8").trim().split(/\r?\n/);
const cols = header.split(",");
const trace = rows.map(row=>Object.fromEntries(row.split(",").map((x,i)=>[cols[i],+x])));
const fields = ["face_dlnrho","face_dlnT","face_dlnrhoT"];

(async()=>{
  const browser = await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    let checked = 0;
    for (const [run,step,zone] of [[parent,0,131],[child,39,119]]) {
      const target = new URL(url);
      for (const [key,v] of Object.entries({run,view:"contrasts",zone,step})) target.searchParams.set(key,v);
      await page.goto(target.href);
      await page.waitForFunction(()=>window.__ready);
      assert.equal(await page.inputValue("#field"),fields[2]);
      assert.equal(+await page.inputValue("#zone"),zone);
      const samples = trace.filter(r=>run===parent ? r.step<=27 : r.step>=27);
      const values = await page.evaluate(({samples,fields,zone,step})=>{
        const {RUNS,ST,PANELS}=window.__ex, R=RUNS[ST.run];
        const index=PANELS.findIndex(p=>p.c.some(([name])=>name===fields[2]));
        const frame=R.frames[ST.i];
        if(!PANELS[index].face || frame.s.step!==step ||
           !document.querySelector("#profileValue"+index).textContent.includes("r "+fmt(10**frame.f.logr_o[zone-1])+" R☉") ||
           !R.desc[fields[2]].includes("mean particle mass") ||
           document.documentElement.scrollWidth>innerWidth) throw Error("Wrong step, face or layout");
        const missing=faceContrasts({logrho:[-18,-18,NaN],logT:[3,3,4]});
        if(missing.face_dlnrhoT[0]!==0 || !Number.isNaN(missing.face_dlnrhoT[1])) throw Error("Missing data or tie");
        return samples.map(({step,face})=>{
          const {f}=R.frames.find(fr=>fr.s.step===step), i=face-1;
          if(!fields.every(k=>Number.isNaN(f[k].at(-1)))) throw Error("Unexpected exterior value");
          return {v:fields.map(k=>f[k][i]),logs:[f.logrho[i],f.logrho[i+1],f.logT[i],f.logT[i+1]]};
        });
      },{samples,fields,zone,step});
      for(const [i,{v,logs}] of values.entries()) {
        const r=samples[i];
        // Each normal Float32 log carries up to half a unit in its last place.
        // Bound the error against the original Float64 logs reconstructed from
        // density and temperature. Include the two conversions of log base.
        const bound=(x,y)=>Math.LN10*(Math.abs(x)+Math.abs(y))*2**-24/(1-2**-24)+4*Number.EPSILON;
        const a=bound(logs[0],logs[1]), b=bound(logs[2],logs[3]);
        assert(Math.abs(v[0]-r.dlnrho)<=a && Math.abs(v[1]-r.dlnT)<=b);
        assert.equal(v[2],v[0]+v[1]);
        checked++;
      }
      const [download]=await Promise.all([page.waitForEvent("download"),page.click("#profileCSV")]);
      const [head,...lines]=fs.readFileSync(await download.path(),"utf8").trimEnd().split(/\r?\n/);
      const names=JSON.parse("["+head+"]"), row=lines[zone-1].split(",");
      const idx=samples.findIndex(r=>r.step===step && r.face===zone);
      assert.deepEqual(fields.map(k=>+row[names.indexOf(k)]),values[idx].v);
      for(const k of fields) assert.equal(lines.at(-1).split(",")[names.indexOf(k)],"");
    }
    // Optional sampling trial shares the first 28 clocks with the parent.
    if (trial) {
      const target = new URL(url);
      for (const [k,v] of Object.entries({run:trial,compare:parent,step:27,zone:119,view:"contrasts"}))
        target.searchParams.set(k,v);
      const saved = JSON.stringify([child]);
      await page.evaluate(s=>localStorage.setItem("cmpRuns2",s),saved);
      await page.goto(target.href);
      await page.waitForFunction(()=>window.__ready);
      assert.equal(await page.inputValue("#ovr"),parent);
      assert.equal(await page.inputValue("#mtch"),"time_s");
      assert.equal(await page.inputValue("#zone"),"119");
      assert.equal(await page.isVisible("#linkWarning"),false);
      assert((await page.textContent("#key")).includes(parent+" at step 27 (exact elapsed time"));
      await page.evaluate(({trial,parent})=>{
        const {RUNS,ST}=window.__ex, frames=RUNS[trial].frames;
        if (ST.run!==trial || frames[ST.i].s.step!==27 || frames.length<29 ||
            document.documentElement.scrollWidth>innerWidth) throw Error("Wrong trial selection or layout");
        for (const {s} of frames.slice(0,28)) {
          const overlays=overlayList(s);
          if (overlays.length!==1 || overlays[0].k!==parent || overlays[0].fr?.s.step!==s.step)
            throw Error("Wrong comparison at step "+s.step);
        }
      },{trial,parent});
      await page.click("#next");
      assert.match(await page.textContent("#key"),/no identical saved time/);
      for (const other of [trial,"absent-run"]) {
        target.searchParams.set("compare",other);
        await page.goto(target.href);
        await page.waitForFunction(()=>window.__ready);
        assert.equal(await page.isVisible("#linkWarning"),true);
        assert.equal(await page.inputValue("#ovr"),"none");
        assert.equal(await page.evaluate(()=>localStorage.getItem("cmpRuns2")),saved);
      }
      console.log("28 matched clocks, unmatched next step, saved selections and invalid links checked");
    }
    assert.deepEqual(errors,[]);
    console.log(checked,"checkpoint face comparisons including the continuation join, two mobile CSV exports");
  } finally {
    await browser.close();
  }
})().catch(e=>{console.error(e);process.exitCode=1});
