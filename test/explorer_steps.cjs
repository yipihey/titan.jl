// node test/explorer_steps.cjs URL_WITH_RUN MANAGED_RUN [candidate.html]
// Verify the actual per-step export, then stress-test an isolated copy of
// the in-browser data with sparse profiles and a single narrow retry spike.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const {download} = require("./explorer_numeric_csv.cjs");
const [url,dir,candidate] = process.argv.slice(2);
const constants = fs.readFileSync(path.join(__dirname,"../src/Constants.jl"),"utf8");
const G = Number(constants.match(/const G_NEWTON\s*=\s*([\d.e+-]+)/)[1]);
const [header,...records] = fs.readFileSync(path.join(dir,"export/perf.csv"),"utf8").trim().split("\n");
const names = header.split(",");
assert(records.length > 1);
const meta = JSON.parse(fs.readFileSync(path.join(dir,"export/frames.json"),"utf8"));
const times = new Map(meta.frames.map(f=>[f.s[meta.scalars.indexOf("step")],f.s[meta.scalars.indexOf("time_s")]]));
const tails = new Map(meta.frames.map(f=>[f.s[meta.scalars.indexOf("step")],f.s[meta.scalars.indexOf("time_lo_s")] ?? 0]));
const low = row => names.includes("time_lo_s") ? Number(row[names.indexOf("time_lo_s")]) : 0;
const [solver,...steps] = fs.readFileSync(path.join(dir,"solver.csv"),"utf8").trim().split("\n");
const requests = new Map();
const counts = new Map(steps.map(line=>{
  const row = line.split(","), get = name => +row[solver.split(",").indexOf(name)];
  requests.set(get("step"),get("h2_transfers")+get("h2_reuses"));
  return [get("step"),get("time_s")===times.get(get("step")) ? get("gmres") : NaN];
}));

const gas = new Map(), linear = new Map(), newton = new Map(), predicted = new Map();
const stages = path.join(dir,"h2_stages.csv");
if (fs.existsSync(stages)) {
  const [header,...lines] = fs.readFileSync(stages,"utf8").trim().split("\n");
  const col = header.split(",").indexOf("gmres");
  const nit = header.split(",").indexOf("newton");
  const pred = header.split(",").indexOf("predictions");
  for (const line of lines) {
    const [step,stage,solves] = line.split(",");
    if (!gas.has(+step)) gas.set(+step,{});
    gas.get(+step)[stage] = +solves;
    if (stage==="endpoint" && pred>=0) predicted.set(+step,Number(line.split(",")[pred]));
    if (nit>=0) {
      if (!newton.has(+step)) newton.set(+step,{});
      newton.get(+step)[stage] = Number(line.split(",")[nit]);
    }
    if (col>=0) linear.set(+step,(linear.get(+step)??0)+Number(line.split(",")[col]));
  }
}
const gasKeys = ["h2_midpoint_solves","h2_endpoint_solves","h2_gas_solves","newton_per_h2_solve"];
const proposals = new Map(), checks = path.join(dir,"radiation_midpoints.csv");
if (fs.existsSync(checks)) {
  const [head,...lines] = fs.readFileSync(checks,"utf8").trim().split("\n");
  const groups = new Map();
  for (const line of lines) {
    const fields = line.split(","), get = name => fields[head.split(",").indexOf(name)];
    const k = +get("step");
    if (!groups.has(k)) groups.set(k,[]);
    groups.get(k).push({dt:+get("dt_s"),retry:+get("fraction")>+get("limit")});
  }
  for (const line of records) {
    const fields = line.split(","), get = name => fields[names.indexOf(name)];
    const step = +get("step"), attempts = groups.get(step);
    if (!times.has(step) || get("mode")!=="trbdf2" || +get("rej_newton")!==0 || !(+get("rej_err")>0)
        || attempts?.length!==+get("rej_err")+1) continue;
    assert.equal(attempts.at(-1).dt,+get("dt_s"));
    const rad = attempts.filter(r=>r.retry).length;
    proposals.set(step,[attempts[0].dt,rad,attempts.length-1-rad]);
  }
}
const cutKeys = ["tr_first_dt_s","tr_midpoint_retries","tr_curvature_retries"];
async function verifyData(page) {
  const [file] = await Promise.all([page.waitForEvent("download"),page.click("#stepsCSV")]);
  const [columns,...csv] = fs.readFileSync(await file.path(),"utf8").trim().split("\r\n");
  const keys = JSON.parse("["+columns+"]").slice(3);
  const rawKeys = names.filter(k=>k!=="time_lo_s");
  assert.deepEqual(keys,[...rawKeys,"t_ff_s","dt_over_t_ff","dt_over_wall","gmres","clock_increment_s","clock_minus_dt_s",
    ...(names.includes("time_lo_s") ? ["time_lo_s"] : []),
    ...([...gas].some(([k,v])=>times.has(k) && v.endpoint) ? gasKeys : []),
    ...([...linear.keys()].some(k=>times.has(k)) ? ["gmres_h2","gmres_outside_h2"] : []),
    ...([...newton.keys()].some(k=>times.has(k)) ? ["h2_midpoint_newton","h2_endpoint_newton"] : []),
    ...([...newton.keys()].some(k=>times.has(k) && linear.has(k)) ? ["gmres_per_h2_newton"] : []),
    ...([...newton.keys()].some(k=>times.has(k) && requests.get(k)>=2*(gas.get(k).midpoint?2:1)) ?
       ["h2_unrefreshed_min"] : []), ...(proposals.size ? cutKeys : [])]);
  assert.equal(csv.length,records.length);
  for (const [i,record] of records.entries()) {
    const row = csv[i].split(",").slice(3);
    const raw = record.split(",");
    names.forEach((name,j)=>{
      const v = row[keys.indexOf(name)];
      if (name==="mode") assert.equal(JSON.parse(v),raw[j]);
      else assert.equal(v==="" ? NaN : Number(v), raw[j]==="" ? NaN : Number(raw[j]));
    });
    const rho = +raw[names.indexOf("rho_c")], dt = +raw[names.indexOf("dt_s")];
    const rate = Math.sqrt(32*G*rho/(3*Math.PI));
    const get = key => row[keys.indexOf(key)], step = +raw[names.indexOf("step")];
    if (proposals.size) {
      const expected = proposals.get(step);
      assert.deepEqual(cutKeys.map(get),expected ? expected.map(String) : ["","",""]);
    }
    assert(Math.abs(Number(get("t_ff_s"))*rate-1)<8*Number.EPSILON);
    assert(Math.abs(Number(get("dt_over_t_ff"))/(dt*rate)-1)<8*Number.EPSILON);
    const wall = +raw[names.indexOf("wall_s")];
    assert.equal(get("dt_over_wall"),wall>0 ? String(dt/wall) : "");
    const gmres = times.get(step)===+raw[names.indexOf("t_s")] && tails.get(step)===low(raw) ? counts.get(step) : NaN;
    assert.equal(get("gmres"),Number.isFinite(gmres) ? String(gmres) : "");
    if (keys.includes("h2_endpoint_newton")) {
      const stages = Number.isFinite(gmres) ? newton.get(step) : null;
      for (const stage of ["midpoint","endpoint"])
        assert.equal(get("h2_"+stage+"_newton"),String(stages?.[stage] ?? ""));
    }
    if (keys.includes("gmres_h2")) {
      const staged = linear.get(step);
      assert.equal(get("gmres_h2"),staged<=gmres ? String(staged) : "");
      assert.equal(get("gmres_outside_h2"),staged<=gmres ? String(gmres-staged) : "");
    }
    if (keys.includes(gasKeys[0])) {
      const stages = Number.isFinite(gmres) && gas.get(step);
      const total = stages?.endpoint + (stages?.midpoint || 0);
      const n = newton.get(step);
      const retained = n?.endpoint + (n?.midpoint ?? 0);
      const expected = total ? [stages.midpoint ?? "",stages.endpoint,total,retained ? retained/total : ""] : ["","","",""];
      assert.deepEqual(gasKeys.map(get),expected.map(String));
      if (keys.includes("h2_unrefreshed_min")) {
        const nStages = stages?.midpoint ? 2 : 1;
        const initial = nStages===2 && predicted.get(step)===0 ? 2 : 1;
        const bound = total && retained && requests.get(step)>=2*nStages ?
          String(Math.max(0,total+initial-requests.get(step))) : "";
        assert.equal(get("h2_unrefreshed_min"),bound);
      }
      if (keys.includes("gmres_per_h2_newton"))
        assert.equal(get("gmres_per_h2_newton"),total && retained && linear.get(step)<=gmres ? String(linear.get(step)/retained) : "");
    }
    const prev = i && records[i-1].split(",");
    const consecutive = prev && +prev[names.indexOf("step")]===step-1;
    const before = consecutive ? +prev[names.indexOf("t_s")] : times.get(step-1);
    const clock = (+raw[names.indexOf("t_s")] - before) + (low(raw)-(consecutive ? low(prev) : tails.get(step-1)));
    assert.equal(get("clock_increment_s"), Number.isFinite(clock) ? String(clock) : "");
    assert.equal(get("clock_minus_dt_s"), Number.isFinite(clock) && dt>0 ? String(clock-dt) : "");
  }
  assert.equal(await page.isVisible("#attemptNote"),proposals.size>0);
  if (proposals.size) {
    const [step,[,rad,curve]] = [...proposals].at(-1);
    await page.locator("#costStep").fill(String(step));
    await page.locator("#costStep").press("Tab");
    assert((await page.textContent("#pv2")).includes("first "));
    assert((await page.textContent("#pv4")).endsWith("curvature "+curve+" · radiation "+rad));
    for (const id of ["pv2","pv4"])
      assert(await page.locator("#"+id).evaluate(v=>v.scrollHeight<=v.clientHeight+1));
  }
  if (keys.includes(gasKeys[0])) {
    const k = [...gas.keys()].reverse().find(k=>times.has(k) && gas.get(k).midpoint);
    if (k!==undefined) {
      await page.locator("#costStep").fill(String(k));
      await page.locator("#costStep").press("Tab");
      const {midpoint:m,endpoint:e} = gas.get(k);
      if (keys.includes("h2_unrefreshed_min") && newton.has(k) && requests.get(k)>=4) {
        assert(await page.isVisible("#pf16"));
        const initial = predicted.get(k)===0 ? 2 : 1;
        assert.equal(await page.textContent("#pv16"),"step "+k+" · ≥ "+Math.max(0,m+e+initial-requests.get(k)));
      }
      assert.equal(await page.textContent("#pv11"),"step "+k+" · "+(m+e)+" · TR "+m+" + end "+e);
      if (newton.has(k)) {
        const {midpoint,endpoint} = newton.get(k);
        assert((await page.textContent("#pv3")).includes(" · TR "+midpoint+" + end "+endpoint));
        assert(await page.locator("#pv3").evaluate(v=>
          v.scrollHeight<=v.clientHeight+1 && v.scrollWidth<=v.clientWidth+1));
      }
      if (newton.has(k)) assert(!((await page.textContent("#pv12")).includes("–")));
      if (linear.has(k)) {
        assert.equal(await page.textContent("#pv13"),"step "+k+" · "+linear.get(k));
        assert.equal(await page.textContent("#pv14"),"step "+k+" · "+(counts.get(k)-linear.get(k)));
      }
    }
  }
  const ratios = await page.evaluate(()=>{
    const row = "step,t_s,dt_s,mode,newton_iters,time_lo_s\n266,100,2,";
    function read(mode,extra) {
      const s = {step:266,time_s:100,time_lo_s:0.001,dt_s:2,newton:109,h2_endpoint_solves:17,...extra};
      const [r] = parsePerf(row+mode+",109,0.001\n",[{s}]);
      return [r.h2_gas_solves,r.newton_per_h2_solve].map(x=>Number.isFinite(x)?x:null);
    }
    return [read("trbdf2",{h2_midpoint_solves:17}),read("trbdf2",{}),read("be_fallback",{}),
            read("be",{time_lo_s:0}),read("be",{dt_s:1}),read("be",{newton:108}),
            read("be",{h2_endpoint_solves:0}),read("be",{h2_midpoint_solves:2})];
  });
  const gap = [null,null];
  assert.deepEqual(ratios,[[34,null],gap,[17,null],gap,gap,[17,null],gap,gap]);
  // The accepted attempt includes three extra Newton iterations and the
  // full GMRES counter includes ten iterations outside the saved stages.
  assert.deepEqual(await page.evaluate(()=>{
    const s = {step:2,time_s:2,time_lo_s:0,dt_s:1,newton:12,h2_endpoint_solves:2,h2_midpoint_solves:2,
      h2_midpoint_newton:4,h2_endpoint_newton:5,h2_midpoint_gmres:20,h2_endpoint_gmres:25,gmres:55};
    const [r] = parsePerf("step,t_s,dt_s,mode,newton_iters,time_lo_s\n2,2,1,trbdf2,12,0\n",[{s}]);
    return [r.newton_per_h2_solve,r.gmres_per_h2_newton,r.gmres_outside_h2];
  }),[9/4,5,10]);
  assert.deepEqual(await page.evaluate(()=>{
    const sample = (h2_transfers,h2_reuses,h2_endpoint_predictions=0)=>{
      const s = {step:2,time_s:2,time_lo_s:0,dt_s:1,newton:27,h2_endpoint_solves:3,h2_midpoint_solves:18,
        h2_midpoint_newton:21,h2_endpoint_newton:6,h2_transfers,h2_reuses,h2_endpoint_predictions};
      return parsePerf("step,t_s,dt_s,mode,newton_iters,time_lo_s\n2,2,1,trbdf2,27,0\n",[{s}])[0].h2_unrefreshed_min;
    };
    return [sample(5,2),sample(6,1),sample(25,2),sample(5),sample(2,1),sample(6,-1),
            sample(5,2,1),sample(5,2,NaN),sample(2,1,1)];
  }),[16,16,0,NaN,NaN,NaN,15,15,NaN]);
  const breakdown = await page.evaluate(()=>{
    function read(mode,extra) {
      const s = {step:2,time_s:2,time_lo_s:0,dt_s:1,newton:12,h2_endpoint_solves:2,h2_endpoint_newton:5,...extra};
      const [r] = parsePerf("step,t_s,dt_s,mode,newton_iters,time_lo_s\n2,2,1,"+mode+",12,0\n",[{s}]);
      return stageReadout(r.newton_iters,r.h2_midpoint_newton,r.h2_endpoint_newton);
    }
    const tr = h2_midpoint_newton=>read("trbdf2",{h2_midpoint_solves:2,h2_midpoint_newton});
    return [tr(7),tr(4),tr(8),tr(undefined),tr(-1),tr(.5),read("be_fallback",{}),
            read("be",{dt_s:2}),read("be",{newton:11}),read("be",{h2_endpoint_newton:undefined})];
  });
  assert.deepEqual(breakdown,["12 · TR 7 + end 5","12 · TR 4 + end 5 + 3 other",
    "12","12","12","12","12 · end 5 + 7 other","12","12","12"]);
  const work = await page.evaluate(()=>{
    function split(mode,extra) {
      const s = {step:2,time_s:2,time_lo_s:.01,dt_s:1,gmres:10,h2_endpoint_solves:1,h2_endpoint_gmres:4,...extra};
      const [r] = parsePerf("step,t_s,dt_s,mode,time_lo_s\n2,2,1,"+mode+",.01\n",[{s}]);
      return [r.gmres_h2,r.gmres_outside_h2].map(x=>Number.isFinite(x)?x:null);
    }
    const tr = h2_midpoint_gmres=>split("trbdf2",{h2_midpoint_solves:1,h2_midpoint_gmres});
    return [tr(6),tr(0),tr(7),tr(undefined),tr(-1),tr(.5),split("be_fallback",{}),
            split("be",{h2_midpoint_gmres:0}),split("be",{dt_s:2}),split("be",{time_lo_s:0}),
            split("be",{gmres:2**53}),split("be",{h2_endpoint_gmres:undefined})];
  });
  assert.deepEqual(work,[[10,0],[4,6],gap,gap,gap,gap,[4,6],gap,gap,gap,gap,gap]);
  console.log("Verified",csv.length,"accepted steps, time ratios, GMRES, H₂ work and raw fields");
}

async function verifyCentralHistory(page) {
  const result = await page.evaluate(()=>{
    const {RUNS,ST}=window.__ex, R=RUNS[ST.run];
    const frames = R.frames, start=frames[0].s, end=frames.at(-1).s;
    const first=intervalCost(R.perf,start,end), reverse=intervalCost(R.perf,end,start);
    if (!first || JSON.stringify(first)!==JSON.stringify(reverse)) throw Error("Inconsistent interval");
    const a={step:0,time_s:0}, b={step:4,time_s:4};
    const data=[204,281,241,281].map((T_c,i)=>({step:i+1,t_s:i+1,dt_s:1,T_c,rho_c:4-i}));
    const sparse=intervalCost(data,a,b);
    const linear=[0,8,2,8].map((extra,i)=>({...data[i],gmres:extra+1,gmres_h2:1,gmres_outside_h2:extra}));
    const full=intervalCost(linear,a,b);
    if (full.gmres_outside_h2_fraction!==18/22 || full.gmres_outside_h2_peak!==8 ||
        full.gmres_outside_h2_peak_step!==2) throw Error("Wrong linear work or peak tie");
    const noExtra=intervalCost(linear,a,{step:1,time_s:1});
    if (noExtra.gmres_outside_h2_fraction!==0 || noExtra.gmres_outside_h2_peak!==0 ||
        !Number.isNaN(noExtra.gmres_outside_h2_peak_step)) throw Error("Spurious peak");
    linear[0].gmres=linear[0].gmres_h2=0;
    if (!Number.isNaN(intervalCost(linear,a,{step:1,time_s:1}).gmres_outside_h2_fraction))
      throw Error("Fraction defined with no linear work");
    delete linear[1].gmres_h2;
    const missing=intervalCost(linear,a,b);
    if (![missing.gmres_outside_h2_fraction,missing.gmres_outside_h2_peak,
          missing.gmres_outside_h2_peak_step].every(Number.isNaN)) throw Error("Incomplete stages");
    data[1].T_c=NaN;
    const partial=intervalCost(data,a,b);
    const changes=[2,2,1,2].map((dt_s,i)=>({step:i+1,t_s:[2,4,5,7][i],dt_s,
      h2_gas_solves:2,newton_iters:4}));
    const sample=intervalCost(changes.map(r=>({...r,step:r.step+1})),
      {step:1,time_s:0,dt_s:1},{step:5,time_s:7});
    if(sample.dt_reversals!==2 || sample.dt_comparisons!==4 ||
       sample.dt_largest_drop_step!==4 || sample.dt_largest_drop_fraction!==.5 ||
       sample.accepted_newton!==16 || sample.accepted_h2_gas_solves!==8 ||
       sparse.dt_comparisons!==3 || sparse.dt_reversals!==0 || sparse.dt_largest_drop_fraction!==0 ||
       !Number.isNaN(sparse.dt_largest_drop_step) || !Number.isNaN(sparse.accepted_h2_gas_solves))
      throw Error("Incorrect step or solve counts");
    const single=intervalCost(changes,{...a,dt_s:9},{step:1,time_s:2});
    if(single.dt_comparisons!==0 || !Number.isNaN(single.dt_largest_drop_fraction) ||
       !Number.isNaN(single.dt_reversals)) throw Error("Undefined change at first step");
    if (sparse.max_T_c_step!==2 || sparse.range_T_c_K!==77 || sparse.min_rho_c_step!==4 ||
        !Number.isNaN(partial.range_T_c_K) || partial.max_rho_c_g_cm3!==4 ||
        intervalCost(data.slice(1),a,b)) throw Error("Sparse interval failure");
    return first;
  });
  const rows=records.map(l=>l.split(",").map(Number)).filter(row=>
    row[0]>result.from_step && row[0]<=result.to_step);
  for (const [field,unit] of [["T_c","K"],["rho_c","g_cm3"]]) {
    const values=rows.map(r=>r[names.indexOf(field)]);
    for (const extreme of ["min","max"]) {
      const v=values.reduce((a,b)=>Math[extreme](a,b));
      assert.equal(result[extreme+"_"+field+"_"+unit],v);
      assert.equal(result[extreme+"_"+field+"_step"],rows[values.indexOf(v)][0]);
    }
  }
  assert.equal(result.range_T_c_K,result.max_T_c_K-result.min_T_c_K);
  assert.equal(result.accepted_newton,rows.reduce((s,r)=>s+r[names.indexOf("newton_iters")],0));
  if (rows.every(([k])=>times.has(k) && linear.has(k))) {
    assert.equal(result.gmres_h2,rows.reduce((s,[k])=>s+linear.get(k),0));
    assert.equal(result.gmres_outside_h2,rows.reduce((s,[k])=>s+counts.get(k)-linear.get(k),0));
    const extra=rows.map(([k])=>counts.get(k)-linear.get(k));
    const peak=extra.reduce((a,b)=>Math.max(a,b),0);
    assert.equal(result.gmres_outside_h2_fraction,result.gmres_outside_h2/result.gmres);
    assert.equal(result.gmres_outside_h2_peak,peak);
    assert.equal(result.gmres_outside_h2_peak_step,peak ? rows[extra.indexOf(peak)][0] : NaN);
  } else {
    assert(Number.isNaN(result.gmres_h2) && Number.isNaN(result.gmres_outside_h2));
  }
  const intervals=rows.map(r=>r[names.indexOf("dt_s")]);
  // A continuation begins with a handoff profile. Its duration is in
  // frames.json even though perf.csv begins on the following step.
  const from=meta.frames.find(f=>f.s[meta.scalars.indexOf("step")]===result.from_step);
  const preceding=from?.s[meta.scalars.indexOf("dt_s")];
  if(result.from_step>0 && preceding>0) intervals.unshift(preceding);
  const changes=intervals.slice(1).map((dt,i)=>(intervals[i]-dt)/intervals[i]);
  const nonzero=changes.filter(x=>x!==0);
  assert.equal(result.dt_comparisons,changes.length);
  assert.equal(result.dt_reversals,nonzero.slice(1).filter((x,i)=>x*nonzero[i]<0).length);
  assert.equal(result.dt_largest_drop_fraction,Math.max(0,...changes));
  if (rows.every(r=>gas.get(r[0])?.endpoint)) {
    assert.equal(result.accepted_h2_gas_solves,rows.reduce((s,r)=>{
      const g=gas.get(r[0]);
      return s+g.endpoint+(g.midpoint||0);
    },0));
  }
  await page.evaluate(()=>window.__ex.seek(0));
  await page.click("#pin");
  await page.evaluate(()=>{const {seek,RUNS,ST}=window.__ex;seek(RUNS[ST.run].frames.length-1)});
  const [summary] = await download(page,"#intervalCSV");
  for (const [key,value] of Object.entries(result)) {
    if (key.includes("_T_c_") || key.includes("_rho_c_") || /^(dt_|accepted_|gmres)/.test(key))
      assert.equal(summary[key],value);
  }
  assert.match(await page.textContent("#intervalChips"),/central T range/);
  assert.match(await page.textContent("#intervalChips"),/Δt reversals/);
  assert.equal(await page.isVisible("#outsideNote"),Number.isFinite(summary.gmres_outside_h2));
  if (Number.isFinite(summary.gmres_outside_h2_fraction)) {
    const fraction=await page.evaluate(x=>fmt(100*x),summary.gmres_outside_h2_fraction);
    const countChip=page.locator("#intervalChips .chip").filter({hasText:"GMRES outside accepted H₂ stages"});
    assert.equal(await countChip.locator("b").textContent(),summary.gmres_outside_h2+" · "+fraction+"%");
  }
  if (summary.gmres_outside_h2_peak>0) {
    const peakChip=page.locator("#intervalChips .chip").filter({hasText:"peak outside accepted stages"});
    assert.equal(await peakChip.locator("b").textContent(),
      summary.gmres_outside_h2_peak+" · step "+summary.gmres_outside_h2_peak_step);
  }
  assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
  await page.click("#pin");
  console.log("Verified interval",result.from_step,result.to_step,"T range (K)",result.range_T_c_K);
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
    const derived = ["t_ff_s","dt_over_t_ff","dt_over_wall","gmres","gmres_h2","gmres_outside_h2",
      "clock_increment_s","clock_minus_dt_s","h2_midpoint_solves","h2_endpoint_solves",
      "h2_gas_solves","newton_per_h2_solve","h2_midpoint_newton","h2_endpoint_newton","gmres_per_h2_newton","h2_unrefreshed_min"];
    const rows = [Object.keys(R.perf[0]).filter(k=>!derived.includes(k)).join(",")];
    for (let j=0;j<2401;j++) {
      const row = {...R.perf[0],step:j+100,rej_newton:j===1200?7:0,rho_c:j===1200?0:1e-19,T_c:j===1200?291.6164:252};
      if (j===1201) Object.assign(row,{wall_s:0,mode:"be_fallback",err_est:0});
      if (j===1202) Object.assign(row,{mode:"be",err_est:0.125});
      // Actual z19 step 88 would round to 1.00 with the generic formatter.
      if (j===1203) Object.assign(row,{mode:"trbdf2",err_est:1.0001894431864735});
      if (j===1204) Object.assign(row,{mode:"trbdf2",err_est:""});
      rows.push(rows[0].split(",").map(k=>row[k]).join(","));
    }
    const text = rows.join("\n")+"\n", time_s = R.perf[0].t_s, time_lo_s = R.perf[0].time_lo_s ?? 0;
    R.perf = parsePerf(text);
    drawAll();
    const hidden = !document.getElementById("pf8").closest(".card").offsetWidth;
    R.perf = parsePerf(text, [
      {s:{step:1300,time_s,time_lo_s,gmres:100005}},
      {s:{step:1301,time_s:time_s*2,time_lo_s,gmres:8}},
      {s:{step:1302,time_s,time_lo_s,gmres:0}}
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
  assert.equal(await page.textContent("#pv9"),"step 1300 · 291.6164 K");
  assert.equal(await page.textContent("#pv10"),"step 1300 · –");
  assert(stats.hidden);
  assert(await page.locator("#pf8").isVisible());
  assert.equal(await page.textContent("#pv8"),"step 1300 · 100005");
  const chart = page.locator("#pf7");
  const top = () => chart.evaluate(c=>c.getBoundingClientRect().top+scrollY);
  const start = await top();
  for (const [step,pattern] of [
    [1301,/BE fallback · no estimate$/], [1302,/BE · max \|Δln\| 0\.125/],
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
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    for (const touch of [false,true]) {
      const page = await browser.newPage({viewport:{width:touch?375:1300,height:812},isMobile:touch,hasTouch:touch});
      const errors=[];
      page.on("pageerror",e=>errors.push(String(e)));
      page.on("console",m=>{if(m.type()==="error") errors.push(m.text());});
      if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
      await page.goto(url);
      await page.waitForFunction(()=>window.__ready);
      const query = new URL(url).searchParams;
      if (query.get("view")==="steps" && query.has("step")) {
        assert.equal(await page.inputValue("#costStep"),query.get("step"));
        if (newton.has(+query.get("step")) && linear.has(+query.get("step"))) {
          assert(await page.isVisible("#pf15"));
          assert((await page.textContent("#pv15")).startsWith("step "+query.get("step")+" · "));
        }
      }
      assert.match(await page.textContent("#retryNote"),/infrared positivity/);
      assert.deepEqual(await page.locator(".perf:has(#pv4) .key span").allTextContents(),
                       ["stage failure","accuracy test"]);
      await verifyData(page);
      await verifyCentralHistory(page);
      if (!touch) await verifyRefresh(page);
      await verifyInteraction(page,touch);
      assert.deepEqual(errors,[]);
      await page.close();
    }
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
