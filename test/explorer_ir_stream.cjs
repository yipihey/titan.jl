// Verify packed profiles, time histories and both CSV exports.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const [url, data, work, ...traces] = process.argv.slice(2);
function csv(file) {
  const [header,...rows] = fs.readFileSync(file,"utf8").trim().split(/\r?\n/);
  const names = header.replaceAll('"',"").split(",");
  return rows.map(row=>Object.fromEntries(row.split(",").map((v,i)=>[names[i],v])));
}
const expected = csv(data);
const signals = ["stream_emission","stream_out","stream_fraction","stream_storage"];

async function verify(browser,mobile) {
  const page = await browser.newPage({viewport:{width:mobile?375:1280,height:812},isMobile:mobile,hasTouch:mobile});
  const errors = [];
  page.on("pageerror",e=>errors.push(String(e)));
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready);
  const result = await page.evaluate(({expected,signals})=>{
    const {ST,RUNS,seek,PANELS} = window.__ex;
    const run=RUNS[ST.run],frames=run.frames;
    const names=Object.keys(run.desc).filter(k=>k.startsWith("stream_"));
    if(names.length!==6 || frames.length!==expected.length+1) throw Error("Wrong replay");
    if(frames[0].s.stream_fraction!=null && Number.isFinite(frames[0].s.stream_fraction))
      throw Error("Initial signal should be absent");
    for(const row of expected) {
      const a=frames[Number(row.step)];
      const raw=Number(row.raw);
      const values=[raw,Number(row.escaped),Number(row.escaped)/raw,Number(row.storage)/raw];
      if (a.s.time_s!==Number(row.time) || a.s.time_lo_s!==Number(row.time_lo) ||
          signals.some((k,i)=>a.s[k]!==values[i])) throw Error("History mismatch "+row.step);
    }
    const panels=PANELS.filter(p=>p.c.some(([k])=>names.includes(k)));
    if (panels.length!==4) throw Error("Missing panels");
    seek(19);
    return {n:frames[19].n,names,probe:frames[19].f.stream_ray.at(-1),source:run.source.provenance_id};
  },{expected,signals});
  assert.equal(result.n,100);
  assert.equal(await page.locator("#sec_mg h3").filter({hasText:"IR ·"}).count(),4);
  for(const k of signals) await page.selectOption("#ty",k,{timeout:3000});
  for(const k of result.names) await page.selectOption("#field",k,{timeout:3000});
  await page.evaluate(()=>window.__ex.seek(19));
  async function download(name) {
    const [d]=await Promise.all([page.waitForEvent("download"),page.click("#"+name+"CSV")]);
    return csv(await d.path());
  }
  const profiles=await download("profile");
  assert.equal(profiles.length,result.n);
  assert.equal(+profiles.at(-1).step,19);
  assert.equal(+profiles.at(-1).stream_ray,result.probe);
  const times=await download("track");
  assert.equal(times.length,expected.length+1);
  assert.equal(+times[19].stream_fraction,+expected[18].escaped / +expected[18].raw);
  assert(times[19].provenance_sha256.includes(result.source));
  if (work) {
    const steps = new URL(url);
    steps.searchParams.set("view","steps");
    await page.goto(steps.toString());
    await page.waitForFunction(()=>window.__ready && window.__ex.RUNS[window.__ex.ST.run].perf?.length);
    const history = await page.evaluate(()=>{
      const {RUNS,ST} = window.__ex;
      return RUNS[ST.run].perf.map(r=>[r.step,r.gmres_h2,r.gmres_outside_h2]);
    });
    const audit = new Map(csv(work).map(r=>[+r.step,r]));
    for (const newton of traces) {
      const totals = new Map();
      for (const row of csv(newton)) {
        const step = +row.step;
        assert(!audit.has(step));
        if (!totals.has(step)) totals.set(step,{accepted_gmres:0,discarded_gmres:0});
        const key = +row.retained ? "accepted_gmres" : "discarded_gmres";
        totals.get(step)[key] += +row.gmres;
      }
      for (const [step,counts] of totals) audit.set(step,counts);
    }
    assert.equal(history.length,expected.length);
    for (const [k,inside,outside] of history) {
      const measured = audit.get(k);
      if (measured) {
        assert.equal(inside,+measured.accepted_gmres);
        assert.equal(outside,+measured.discarded_gmres);
        audit.delete(k);
      } else {
        assert(!Number.isFinite(inside) && !Number.isFinite(outside));
      }
    }
    assert.equal(audit.size,0);
    assert(await page.isVisible("#pf13") && await page.isVisible("#pf14"));
  }
  assert.deepEqual(errors,[]);
  console.log({mobile,frames:times.length,fields:result.names.length,surface:result.probe});
  await page.close();
}

(async()=>{
  const browser=await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    for (const mobile of [true,false]) await verify(browser,mobile);
  } finally {
    await browser.close();
  }
})().catch(error=>{console.error(error);process.exitCode=1;});
