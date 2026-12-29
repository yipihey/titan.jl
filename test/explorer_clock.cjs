// node test/explorer_clock.cjs URL MANAGED_RUN
// Use a fully sampled clock stop with a final duration below the clock spacing.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const [url,root] = process.argv.slice(2);
const [, ...data] = fs.readFileSync(path.join(root,"solver.csv"),"utf8").trim().split("\n");
const steps = data.map(row=>row.split(",").slice(0,3).map(Number));
const last = steps.at(-1);
const end=last[0];
assert.equal(end,steps.length);
const status=fs.readFileSync(path.join(root,"status.toml"),"utf8");
const attempt=Number(status.match(/^attempt_dt_s = (.*)$/m)[1]);
assert(attempt>0 && last[1]+attempt===last[1]);
const clock = last[1]-steps.at(-2)[1];
assert.equal(clock,0.015625);
assert(last[2]<clock);
async function verify(browser,touch) {
  const page = await browser.newPage({viewport:{width:touch?375:1280,height:812},isMobile:touch,hasTouch:touch});
  const errors=[];
  page.on("pageerror",e=>errors.push(String(e)));
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready);
  assert(await page.isVisible("#clockStop"));
  const stop=await page.textContent("#clockStop");
  for (const value of [end,last[1],attempt,clock]) assert(stop.includes(String(value)));
  await page.selectOption("#ty","T_c");
  await page.selectOption("#tx","recent_s");
  const read = () => page.evaluate(()=>{
    const {RUNS,ST}=window.__ex, R=RUNS[ST.run], track=document.getElementById("track");
    return {xs:track._map.xs.filter(Number.isFinite),step:R.frames[ST.i].s.step,
      top:track.getBoundingClientRect().top+scrollY, overflow:document.documentElement.scrollWidth>innerWidth};
  });
  assert.equal((await read()).xs.length,12);
  await page.fill("#recentCount","2");
  const first = await read();
  assert.equal(first.overflow,false);
  assert.deepEqual(first.xs,[-last[2],0]);
  const position=await page.locator("#track").evaluate(c=>({x:c._map.A.X(c._map.xs.at(-2)),y:55}));
  const track=page.locator("#track");
  if (touch) await track.tap({position}); else await track.click({position});
  assert.equal((await read()).step,end-1);
  assert((await page.textContent("#trv")).includes("step "+(end-1)));
  assert(Math.abs((await read()).top-first.top)<1);
  await page.selectOption("#ty","time_s");
  assert.deepEqual((await read()).xs,first.xs);
  await page.selectOption("#ty","T_c");
  await page.fill("#recentCount","28");
  const span=steps.slice(-27).reduce((sum,row)=>sum+row[2],0);
  assert(Math.abs((await read()).xs[0]+span)<8*Number.EPSILON*span);
  await page.evaluate(async()=>{
    const {RUNS,ST,refresh}=window.__ex;
    RUNS[ST.run].v="force-refresh";
    await refresh();
  });
  assert.equal((await read()).xs.length,28);
  const [file] = await Promise.all([page.waitForEvent("download"),page.click("#trackCSV")]);
  const [columns,...csv]=fs.readFileSync(await file.path(),"utf8").trim().split("\r\n");
  const j=JSON.parse("["+columns+"]").indexOf("recent_s");
  assert(j>=0);
  assert.equal(csv.length,steps.length+1);
  let dt=0;
  for(let i=steps.length;i>=0;i--) {
    const value=csv[i].split(",")[j];
    assert.notEqual(value,"");
    // Ordinary reverse sum may accumulate one rounding per addition.
    assert(Math.abs(Number(value)+dt)<=steps.length*Number.EPSILON*dt);
    if(i) dt+=steps[i-1][2];
  }
  // At this epoch the solver dt is smaller than the clock increment.
  // Pin first in forward and then in reverse chronological order.
  await page.evaluate(k=>window.__ex.seek(k),end-1);
  await page.click("#pin");
  assert(!await page.isVisible("#intervalPanel"));
  await page.evaluate(k=>window.__ex.seek(k),end);
  assert(await page.isVisible("#intervalPanel"));
  const [one] = await Promise.all([page.waitForEvent("download"),page.click("#intervalCSV")]);
  function summary(file) {
    const [head,row] = fs.readFileSync(file,"utf8").trim().split("\r\n");
    const values = row.split(",");
    return Object.fromEntries(JSON.parse("["+head+"]").map((k,i)=>[k,values[i]]));
  }
  const single = summary(await one.path());
  assert.equal(+single.duration_s,last[2]);
  assert.equal(+single.clock_increment_s,clock);
  assert.equal(+single.accepted,1);
  await page.click("#pin");
  await page.click("#pin");
  await page.evaluate(k=>window.__ex.seek(k),end-27);
  const [multiple] = await Promise.all([page.waitForEvent("download"),page.click("#intervalCSV")]);
  const range = summary(await multiple.path());
  assert.equal(+range.from_step,end-27);
  assert.equal(+range.to_step,end);
  assert(Math.abs(+range.duration_s-span) < 8*Number.EPSILON*span);
  const total = i => data.slice(-27).reduce((a,line)=>a+Number(line.split(",")[i]),0);
  assert.equal(+range.gmres,total(6));
  assert.equal(+range.rejected_newton,total(8));
  assert.equal(+range.rejected_error,total(9));
  const timings=fs.readFileSync(path.join(root,"export/perf.csv"),"utf8").trim().split("\n").slice(-27);
  const wall=timings.reduce((a,line)=>a+Number(line.split(",")[3]),0);
  assert.equal(+range.wall_s,wall);
  const retryIndices=data.slice(-27).flatMap((line,i)=>{
    const values=line.split(",");
    return +values[8]+(+values[9])>0 ? [i] : [];
  });
  const retryWall=retryIndices.reduce((sum,i)=>sum+Number(timings[i].split(",")[3]),0);
  assert.equal(+range.retried_steps,retryIndices.length);
  assert.equal(+range.wall_s_on_retried_steps,retryWall);
  assert.equal(+range.retried_wall_fraction,retryWall/wall);
  assert.match(await page.innerText("#intervalChips"),/wall time on those steps/i);
  assert.equal(+range.simulated_s_per_wall_s,+range.duration_s/wall);
  assert.equal((await read()).overflow,false);
  await page.click("#pin");
  assert(!await page.isVisible("#intervalPanel"));
  const sparse = await page.evaluate(()=>{
    const mk=(step,time_s,dt_s)=>({s:{step,time_s,dt_s}});
    const frames=[mk(10,100,1),mk(12,105,2)];
    const rows=[{step:11,t_s:103,dt_s:3},{step:12,t_s:105,dt_s:2},{step:13,t_s:106,dt_s:1}];
    function test(v) {recentOffsets(frames,v);return frames.map(f=>f.s.recent_s)}
    const a=test(rows), b=test(rows.slice(1)), c=test([{...rows[0],dt_s:2},rows[1]]);
    const d=test([rows[0],{...rows[1],t_s:106}]);
    const span=history=>intervalCost(history,frames[0].s,frames[1].s);
    const partial=span(rows);
    if (!(partial.duration_s===5 && Number.isNaN(partial.gmres) && Number.isNaN(partial.wall_s) &&
          !span(rows.slice(1)) && !span([{...rows[0],dt_s:2},rows[1]]) &&
          !span([rows[0],{...rows[1],dt_s:3,t_s:106}]))) throw Error("Incomplete interval accepted");
    frames.push(mk(13,106,1));
    return [a,b,c,d,test(rows),test([])];
  });
  assert.deepEqual(sparse,[[-5,0],[NaN,0],[NaN,0],[NaN,NaN],[-6,-1,0],[NaN,-1,0]]);
  const split = await page.evaluate(()=>{
    const t=1e14, dt=1/1024;
    const frames=[0,1,2].map(step=>({s:{step,time_s:t,time_lo_s:step*dt,dt_s:dt,gmres:4}}));
    const rows=parsePerf("step,t_s,dt_s,time_lo_s\n1,"+t+","+dt+","+dt+"\n2,"+t+","+dt+","+2*dt+"\n",frames);
    recentOffsets(frames,rows);
    const span=()=>intervalCost(rows,frames[0].s,frames[2].s);
    const good=span();
    rows[0].time_lo_s=0;
    return [frames.map(f=>f.s.recent_s),good.duration_s,good.clock_increment_s,good.gmres,
      rows[0].clock_minus_dt_s,span(),sameClock(frames[1].s,frames[2].s)];
  });
  assert.deepEqual(split,[[-2/1024,-1/1024,0],2/1024,2/1024,8,0,null,false]);
  assert.deepEqual(errors,[]);
  console.log(touch?"touch":"desktop","history verified",csv.length,"frames, last 27 steps",span);
  await page.close();
}
(async()=>{
  const browser=await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {await verify(browser,false);await verify(browser,true);}
  finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
