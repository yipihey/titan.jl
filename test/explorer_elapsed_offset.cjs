// node test/explorer_elapsed_offset.cjs RUN57_URL RUN56_DIAGNOSTICS RUN57_DIAGNOSTICS [candidate.html]
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read} = require("./explorer_numeric_csv.cjs");
const [url,oldFile,newFile,candidate] = process.argv.slice(2);
const oldRows = read(oldFile), current = read(newFile).find(r=>r.step===181);
const elapsed = r=>(r.time_s-current.time_s)+(r.time_lo_s-current.time_lo_s);
const nearest = offset=>oldRows.reduce((a,b)=>Math.abs(offset(b))<Math.abs(offset(a)) ? b : a);

(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    if (candidate) await page.route(url,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready && window.__ex.RUNS.run57?.frames.length>181);
    await page.selectOption("#ovr","run56");
    await page.waitForFunction(()=>window.__ex.RUNS.run56?.frames.length>=366);
    await page.evaluate(()=>window.__ex.seek(181));
    for (const [key,r] of [["step",oldRows.find(r=>r.step===181)],
                           ["logn_c",nearest(r=>r.logn_c-current.logn_c)],
                           ["time",nearest(elapsed)]]) {
      await page.selectOption("#mtch",key);
      const label = await page.textContent("#key");
      assert(label.includes("run56 at step "+r.step+" ("),label);
      if (key==="time") {
        assert.doesNotMatch(label,/earlier|later/);
      } else {
        const years = elapsed(r)/31557600;
        const text = Math.abs(years).toPrecision(3)+" yr "+(years<0 ? "earlier" : "later");
        assert(label.includes(text),label);
      }
      const view = await page.evaluate(()=>{
        const {RUNS,ST}=window.__ex;
        const sample = match("run56",RUNS[ST.run].frames[ST.i].s).fr.s;
        return {width:document.documentElement.scrollWidth,temperature:sample.T_c};
      });
      assert(view.width<=375);
      assert.equal(view.temperature,r.T_c);
      console.log(key,r.step,elapsed(r)/31557600,r.T_c);
    }
    const clocks = await page.evaluate(()=>{
      const a = {time_s:1e14,time_lo_s:0.001};
      return [elapsedOffset(a,a),elapsedOffset({time_s:1e14},a),
              elapsedOffset({time_s:1e14,time_lo_s:0.002},a),
              elapsedOffset({time_s:1e14,time_lo_s:null},a),elapsedOffset({t_yr:5},a)];
    });
    assert.deepEqual(clocks,[" · same elapsed time"," · 0.00100 s earlier"," · 0.00100 s later","",""]);
    assert.deepEqual(errors,[]);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
