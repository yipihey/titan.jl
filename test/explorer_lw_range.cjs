// node test/explorer_lw_range.cjs 'URL?run=run92&view=lw-range&step=194' hot.csv
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,file] = process.argv.slice(2);
(async()=>{
  const audit = read(file);
  assert(audit.length);
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    for (const width of [375,1280]) {
      const page = await browser.newPage({viewport:{width,height:812},isMobile:width===375,hasTouch:width===375});
      const errors = [];
      page.on("pageerror",e=>errors.push(String(e)));
      await page.goto(url);
      await page.waitForFunction(()=>window.__ready);
      assert.equal(await page.inputValue("#ty"),"lw_outside_zones");
      assert.match(await page.textContent("#chemNote"),/lower bound/);
      const selected=Number(new URL(url).searchParams.get("step"));
      const current=audit.find(r=>r.step===selected);
      assert.match(await page.textContent("#chips"),new RegExp("10,000 K"+current.outside+" shells"));
      const history=await download(page,"#trackCSV");
      const samples=new Map(history.map(r=>[r.step,r]));
      assert.equal(samples.get(audit[0].step-1).lw_outside_zones,0);
      for (const s of audit) assert.equal(samples.get(s.step).lw_outside_zones,s.outside);
      assert(await page.evaluate(()=>{
        const check=lwOutsideFit;
        return [1,4,NaN,Infinity].every(t=>Number.isNaN(check(t))) &&
          check(0.99)===1 && check(4.01)===1 && check(3.99)===0 && check(1.01)===0;
      }));
      let zones=0;
      for (const s of [current,audit.at(-1)]) {
        await page.evaluate(step=>{
          const {RUNS,ST,seek}=window.__ex;
          seek(RUNS[ST.run].frames.findIndex(fr=>fr.s.step===step));
        },s.step);
        const profile=await download(page,"#profileCSV");
        let count=0;
        for (const p of profile) {
          assert.equal(p.step,s.step);
          const flag = p.logT===1 || p.logT===4 || !Number.isFinite(p.logT) ? NaN : Number(p.logT<1||p.logT>4);
          assert.equal(p.lw_outside_fit,flag);
          count+=Number(flag===1);
          zones++;
        }
        assert.equal(count,s.outside);
      }
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      assert.deepEqual(errors,[]);
      console.log(JSON.stringify({width,zones,steps:audit.length,selected,firstOutside:current.outside}));
      await page.close();
    }
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1});
