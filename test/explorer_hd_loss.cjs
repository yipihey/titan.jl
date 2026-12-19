// node test/explorer_hd_loss.cjs BASE_URL RUN_ID spectrum.csv|levels-replay.csv [candidate.html]
const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const fs=require("node:fs");
const [base,run,file,candidate]=process.argv.slice(2);
const url=new URL(base);
url.searchParams.set("run",run);
const hash=require("node:crypto").createHash("sha256").update(fs.readFileSync(file)).digest("hex");
function rows(path) {
  const lines=fs.readFileSync(path,"utf8").trim().replaceAll('"','').split(/\r?\n/);
  const header=lines.shift().split(",");
  return lines.map(line=>Object.fromEntries(line.split(",").map((v,i)=>[header[i],v])));
}
const ref=rows(file);
const levels="tau_bound" in ref[0],inner="inner36_cm" in ref[0];
const paired=levels || inner;
url.searchParams.set("view",inner?"inner-lines":levels?"hd-cooling":"cooling");
const keys=paired ? Object.keys(ref[0]).filter(k=>!["prefix_sha256","step","time_s","time_lo_s","dt_s","centre_K","centre_rho"].includes(k))
  : ["HD_erg_g_s","H2_erg_g_s","other_exchange_loss_erg_g_s","compression_erg_g_s","gas_total_erg_g_s"];
assert.equal(keys.length,inner?3:levels?25:5);
(async()=>{
  const browser=await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--disable-background-networking"]});
  try {
    const p=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    p.setDefaultTimeout(15000);
    const errors=[];
    p.on("pageerror",e=>errors.push(String(e)));
    if (candidate) await p.route(url.href,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await p.goto(url.href);
    await p.waitForFunction(()=>window.__ready);
    assert.equal(await p.inputValue("#run"),run);
    assert.equal(await p.inputValue("#ty"),inner?"@inner-lines":levels?"@hd":"@cooling");
    assert.equal(await p.inputValue("#frame"),String(ref.length));
    assert.match(await p.textContent(paired?"#hdRange":"#coolingRange"),new RegExp("step "+ref.length+"\\."));
    if (inner) assert.match(await p.textContent("#hdRange"),/Radius .* cm/);
    const plot=p.locator("#track");
    await plot.scrollIntoViewIfNeeded();
    const rect=await plot.boundingBox();
    for (const step of inner?[1,55,56,69,192,193,ref.length]:[0,1,55,56,69,ref.length+1]) {
      const x=await plot.evaluate((cv,k)=>cv._map.A.X(k),step);
      await p.mouse.move(rect.x+x,rect.y+40);
      const label=await p.textContent("#trv");
      assert.match(label,new RegExp("^step "+step+" ·"));
      assert.match(label,step>0 && step<=ref.length ?
        (inner ? /HD .*H₂ .*ratio/ : levels ? /Fit .*levels .*ratio/ : /HD .*H₂ .*work/) :
        (levels ? /no HD comparison/ : /no cooling replay/));
      assert.equal((await plot.boundingBox()).y,rect.y);
      if (step===56) {
        await p.mouse.click(rect.x+x,rect.y+40);
        assert.equal(await p.inputValue("#frame"),"56");
      }
      assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    // Pick a fractional location where an integer click would select
    // the preceding step. Retain this test as the live step count grows.
    const probe=await plot.evaluate(cv=>{
      const left=cv.getBoundingClientRect().left;
      for (let pixel=Math.ceil(left); pixel<left+cv.clientWidth-1; pixel++) {
        const a=nearestHistoryFrame(cv._map,pixel-left);
        const b=nearestHistoryFrame(cv._map,pixel+0.75-left);
        if (a!==b && b>0) return {x:pixel+0.75,i:b};
      }
    });
    assert(probe);
    await p.mouse.move(probe.x,rect.y+40);
    assert.match(await p.textContent("#trv"),new RegExp("^step "+probe.i+" ·"));
    await p.mouse.click(probe.x,rect.y+40);
    assert.equal(await p.inputValue("#frame"),String(probe.i));
    await p.evaluate(()=>window.__ex.seek(0));
    await p.touchscreen.tap(probe.x,rect.y+40);
    assert.equal(await p.inputValue("#frame"),String(probe.i));
    if (levels) {
      for (const [key,a,b] of [
        ["@hd","centre_fit_erg_g_s","centre_thin_erg_g_s"],
        ["@hd-cloud","fit_erg_s","thin_erg_s"],
        ["@hd-vacuum","centre_bridge_erg_g_s","centre_vacuum_erg_g_s"]
      ]) {
        await p.selectOption("#ty",key);
        const ratio=Number(ref[56][a])/Number(ref[56][b]);
        const label=await plot.evaluate((cv,r)=>[cv._map.label(window.__ex.RUNS[window.__ex.ST.run].frames[57].s),fmt(r)],ratio);
        assert(label[0].endsWith("ratio "+label[1]),label[0]);
        assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      }
    }
    for (const key of keys) {
      await p.selectOption("#ty","ir_replay_"+key);
      assert.match(await p.textContent("#chemNote"),inner?/Shells 1–36/:levels?/Offline comparison/:/Shell 1/);
    }
    const download=p.waitForEvent("download");
    await p.tap("#trackCSV");
    const data=rows(await (await download).path());
    assert(data.length>ref.length+1);
    for (const [i,row] of data.entries()) {
      const sample=ref[i-1];
      assert.equal(Number(row.step),i);
      assert.equal(row.ir_replay_id,sample?"sha256_"+hash:"");
      for (const key of keys) {
        const value=row["ir_replay_"+key];
        if (sample) {
          assert.notEqual(value,"");
          assert.equal(Number(value),Number(sample[key]));
        } else assert.equal(value,"");
      }
    }
    assert.deepEqual(errors,[]);
    console.log(run,ref.length*keys.length,"values,",data.length,"frames, mobile hover, seek and CSV passed");
  } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
