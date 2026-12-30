// node test/explorer_steps.cjs URL_WITH_RUN MANAGED_RUN
// Verify the actual per-step export, then stress-test an isolated copy of
// the in-browser data with sparse profiles and a single narrow retry spike.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const [url,dir] = process.argv.slice(2);
const constants = fs.readFileSync(path.join(__dirname,"../src/Constants.jl"),"utf8");
const G = Number(constants.match(/const G_NEWTON\s*=\s*([\d.e+-]+)/)[1]);
const [header,...records] = fs.readFileSync(path.join(dir,"export/perf.csv"),"utf8").trim().split("\n");
const names = header.split(",");
assert(records.length > 1);
const meta = JSON.parse(fs.readFileSync(path.join(dir,"export/frames.json"),"utf8"));
const times = new Map(meta.frames.map(f=>[f.s[meta.scalars.indexOf("step")],f.s[meta.scalars.indexOf("time_s")]]));
const low = new Map(meta.frames.map(f=>[f.s[meta.scalars.indexOf("step")],f.s[meta.scalars.indexOf("time_lo_s")] ?? 0]));
const [solver,...steps] = fs.readFileSync(path.join(dir,"solver.csv"),"utf8").trim().split("\n");
const counts = new Map(steps.map(line=>{
  const row = line.split(","), get = name => +row[solver.split(",").indexOf(name)];
  return [get("step"),get("time_s")===times.get(get("step")) ? get("gmres") : NaN];
}));

async function verifyData(page) {
  const [file] = await Promise.all([page.waitForEvent("download"),page.click("#stepsCSV")]);
  const [columns,...csv] = fs.readFileSync(await file.path(),"utf8").trim().split("\r\n");
  const keys = JSON.parse("["+columns+"]").slice(3);
  assert.equal(keys.length,new Set(keys).size);
  for (const k of [...names,"t_ff_s","dt_over_t_ff","dt_over_wall","gmres","clock_increment_s","clock_minus_dt_s"])
    assert(keys.includes(k),k);
  assert.equal(csv.length,records.length);
  for (const [i,record] of records.entries()) {
    const row = csv[i].split(",").slice(3);
    const raw = record.split(",");
    assert.equal(row.length,keys.length);
    const get = name=>row[keys.indexOf(name)];
    names.forEach((name,j)=>{
      if (name==="mode") assert.equal(JSON.parse(get(name)),raw[j]);
      else assert.equal(get(name)==="" ? NaN : Number(get(name)), raw[j]==="" ? NaN : Number(raw[j]));
    });
    const rho = +raw[names.indexOf("rho_c")], dt = +raw[names.indexOf("dt_s")];
    const rate = Math.sqrt(32*G*rho/(3*Math.PI));
    assert(Math.abs(Number(get("t_ff_s"))*rate-1)<8*Number.EPSILON);
    assert(Math.abs(Number(get("dt_over_t_ff"))/(dt*rate)-1)<8*Number.EPSILON);
    const wall = +raw[names.indexOf("wall_s")], step = +raw[names.indexOf("step")];
    assert.equal(get("dt_over_wall"),wall>0 ? String(dt/wall) : "");
    const gmres = times.get(step)===+raw[names.indexOf("t_s")] ? counts.get(step) : NaN;
    assert.equal(get("gmres"),Number.isFinite(gmres) ? String(gmres) : "");
    const prev = i && records[i-1].split(",");
    const before = prev && +prev[names.indexOf("step")]===step-1 ? +prev[names.indexOf("t_s")] : times.get(step-1);
    const lo = line=>names.includes("time_lo_s") ? +line[names.indexOf("time_lo_s")] : 0;
    const prevLo = prev && +prev[names.indexOf("step")]===step-1 ? lo(prev) : low.get(step-1);
    const clock = (+raw[names.indexOf("t_s")] - before) + (lo(raw)-prevLo);
    assert.equal(get("clock_increment_s"), Number.isFinite(clock) ? String(clock) : "");
    assert.equal(get("clock_minus_dt_s"), Number.isFinite(clock) && dt>0 ? String(clock-dt) : "");
  }
  console.log("Verified",csv.length,"accepted steps, time ratios, GMRES and raw fields");
}

async function verifyRefresh(page) {
  const stats = await page.evaluate(async()=>{
    const {RUNS,ST,refresh} = window.__ex;
    const cv = document.getElementById("pf2"), box = cv.getBoundingClientRect();
    const x = box.left + .4*box.width;
    cv.dispatchEvent(new PointerEvent("pointermove",{pointerType:"mouse",clientX:x}));
    const read = ()=>document.getElementById("pv2").textContent;
    const before = read(), old = RUNS[ST.run];
    // Force a full reload of the same completed run, with no pointer event.
    old.v = "reload";
    await refresh();
    const after = read(), shift = cv.getBoundingClientRect().top-box.top;
    const replaced = old !== RUNS[ST.run] && !RUNS[ST.run].err;
    cv.dispatchEvent(new PointerEvent("pointerleave"));
    return {before,after,replaced,shift,restored:read()};
  });
  assert(stats.replaced);
  assert.notEqual(stats.before,stats.restored);
  assert.equal(stats.after,stats.before);
  assert.equal(stats.shift,0);
}

async function verifyInteraction(page,touch) {
  const stats = await page.evaluate(touch=>{
    const {RUNS, ST, drawAll} = window.__ex, R=RUNS[ST.run];
    // Synthesize perf.csv only. Derived fields such as arrays of
    // curvature checks are not CSV cells in the raw solver history.
    const rows = ["step,t_s,dt_s,wall_s,mode,newton_iters,err_est,rej_newton,rej_err,rho_c,T_c"];

    for (let j=0;j<2401;j++) {
      const row = {...R.perf[0],step:j+100,rej_newton:j===1200?7:0,rho_c:j===1200?0:1e-19};
      if (j===1201) Object.assign(row,{wall_s:0,mode:"be_fallback",err_est:0});
      if (j===1202) Object.assign(row,{mode:"be",err_est:0.125});
      // Actual z19 step 88 would round to 1.00 with the generic formatter.
      if (j===1203) Object.assign(row,{mode:"trbdf2",err_est:1.0001894431864735});
      if (j===1204) Object.assign(row,{mode:"trbdf2",err_est:""});
      rows.push(rows[0].split(",").map(k=>row[k]).join(","));
    }
    const text = rows.join("\n")+"\n", time_s = R.perf[0].t_s;
    R.perf = parsePerf(text);
    drawAll();
    const hidden = !document.getElementById("pf8").closest(".card").offsetWidth;
    R.perf = parsePerf(text, [
      {s:{step:1300,time_s,gmres:100005}},
      {s:{step:1301,time_s:time_s*2,gmres:8}},
      {s:{step:1302,time_s,gmres:0}}
    ]);
    drawAll();
    const cv = document.getElementById("pf2"), box=cv.getBoundingClientRect();
    const read = id=>document.getElementById(id).textContent;
    const ctx=cv.getContext("2d"), clear=ctx.clearRect;
    let redraws=0;
    ctx.clearRect = function(...args) { redraws++; return clear.apply(this,args); };
    const x=box.left+cv._A.X(1300);
    cv.dispatchEvent(new PointerEvent(touch?"click":"pointermove",{
      pointerType:touch?"touch":"mouse",clientX:x,clientY:box.top+5
    }));
    const picked = Number(document.getElementById("costStep").value);
    const readout = read("pv4");
    const result = {hidden,readout,picked,redraws,pixelError:cv._A.X(picked)-cv._A.X(1300),
      shift:cv.getBoundingClientRect().top-box.top,
      offset:cv._guide.getBoundingClientRect().left-box.left-cv._A.X(picked)};
    if (!touch) {
      // Same cursor on a longer axis must point into the new history.
      R.perf = [...R.perf,{...R.perf.at(-1),step:4900,rej_newton:0}];
      drawAll();
      result.appended = read("pv4");
      result.appendShift = cv.getBoundingClientRect().top-box.top;
    }
    cv.dispatchEvent(new PointerEvent("pointerleave"));
    return result;
  },touch);
  // Touch click coordinates may be rounded to a whole CSS pixel. Several
  // steps occupy a pixel, so check the exact probe as well as the tap.
  assert(Math.abs(stats.pixelError)<=1);
  if (!touch) {
    assert.equal(stats.picked,1300);
    assert.match(stats.appended,/^step 2500 · stage 0/);
    assert.equal(stats.appendShift,0);
  }
  assert(stats.readout.startsWith("step "+stats.picked+" · stage "+(stats.picked===1300?"7":"0")));
  await page.locator("#costStep").fill("1300");
  await page.locator("#costStep").press("Tab");
  assert.match(await page.textContent("#pv4"),/step 1300 · stage 7(?:\.0+)?, accuracy/);
  assert.match(await page.textContent("#pv6"),/t_ff –/);
  assert(stats.hidden);
  assert(await page.locator("#pf8").isVisible());
  assert.equal(await page.textContent("#pv8"),"step 1300 · 100005");
  const chart = page.locator("#pf7");
  const top = () => chart.evaluate(c=>c.getBoundingClientRect().top+scrollY);
  const start = await top();
  for (const [step,pattern] of [
    [1301,/BE fallback · no estimate$/], [1302,/BE · controller value 0\.125/],
    [1303,/step 1303 · 1\.0001894431864735$/], [1304,/step 1304 · –$/]
  ]) {
    await page.locator("#costStep").fill(String(step));
    await page.locator("#costStep").press("Tab");
    assert.match(await page.textContent("#pv7"),pattern);
    assert.equal(await page.textContent("#pv8"),"step "+step+" · "+(step===1302?"0":"–"));
    if (step===1301) assert.match(await page.textContent("#pv1"),/– sim s\/s/);
    assert(await page.locator("#pv7").evaluate(v=>
      v.scrollHeight<=v.clientHeight+1 && v.scrollWidth<=v.clientWidth+1));
    assert.equal(await top(),start);
  }
  assert.equal(stats.redraws,0);
  assert.equal(stats.shift,0);
  assert(Math.abs(stats.offset)<=1);
}
(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    for (const touch of [false,true]) {
      const page = await browser.newPage({viewport:{width:touch?375:1300,height:812},isMobile:touch,hasTouch:touch});
      const errors=[];
      page.on("pageerror",e=>errors.push(String(e)));
      page.on("console",m=>{if(m.type()==="error") errors.push(m.text());});
      await page.goto(url);
      await page.waitForFunction(()=>window.__ready);
      await verifyData(page);
      if (!touch) await verifyRefresh(page);
      await verifyInteraction(page,touch);
      assert.deepEqual(errors,[]);
      await page.close();
    }
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
