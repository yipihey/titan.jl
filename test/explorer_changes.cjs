// node test/explorer_changes.cjs URL changes.csv [candidate.html]
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,file,candidate] = process.argv.slice(2);

async function check(browser,width) {
  const phone = width===375;
  const page = await browser.newPage({viewport:{width,height:812},isMobile:phone,hasTouch:phone});
  const errors = [];
  page.on("pageerror",err=>errors.push(String(err)));
  if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready);
  for (const name of ["fastest_zone","fastest_dlnrho","fastest_dlnT"]) {
    await page.selectOption("#ty",name,{timeout:3000});
    assert.match(await page.textContent("#chemNote"),/Float32/);
    assert(await page.isVisible("#chemNote"));
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
  }
  const history = await download(page,"#trackCSV");
  assert(Number.isNaN(history[0].fastest_zone));
  let count=0, ambiguous=0;
  const reference = read(file);
  for (const r of reference) {
    const h = history.find(x=>x.step===r.step);
    assert(h);
    if (Number.isNaN(h.fastest_zone)) {
      assert(Number.isNaN(h.fastest_dlnrho) && Number.isNaN(h.fastest_dlnT));
      ambiguous++;
      continue;
    }
    assert.equal(h.fastest_zone,r.shell);
    for (const [key,end] of [["dlnrho",r.rho],["dlnT",r.T_K]]) {
      const b = Math.log(end), a = b-r[key];
      const bound = (Math.abs(a)+Math.abs(b))*2**-24;
      assert(Math.abs(h["fastest_"+key]-r[key])<=bound);
    }
    count++;
  }
  assert(count>0);
  const h = history.find(h=>reference.some(r=>h.step===r.step) && Number.isFinite(h.fastest_zone));
  await page.evaluate(k=>{
    const {RUNS,ST,seek}=window.__ex;
    seek(RUNS[ST.run].frames.findIndex(f=>f.s.step===k));
  },h.step);
  const profile = await download(page,"#profileCSV");
  for (const k of ["dlnrho","dlnT"]) assert.equal(profile[h.fastest_zone-1][k],h["fastest_"+k]);
  assert(await page.evaluate(()=>{
    const old = {s:{step:1},n:2,f:{logrho:[-20,-20],logT:[2,2],logr_o:[0,1]}};
    const f = {...old.f,logrho:[-19,-19+2**-19]};
    return Number.isNaN(logChanges(old,{step:2},f)) &&
      Number.isNaN(logChanges(old,{step:3},f)) && f.dlnrho.every(Number.isNaN) &&
      Number.isNaN(logChanges(old,{step:2},{...f,logr_o:[0,2]})) &&
      Number.isNaN(logChanges(old,{step:2},{...f,logrho:[-19,NaN]}));
  }));
  assert.deepEqual(errors,[]);
  console.log({width,count,ambiguous});
  await page.close();
}
(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {for(const width of [375,1280]) await check(browser,width);}
  finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
