// Compare the history plots and download against the two H₂ ledger terms.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [base,path,step] = process.argv.slice(2);

(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    for (const [width,view,field] of [[390,"line-refresh","h2_refresh_erg"],[1100,"after-h2","after_h2_per_work"]]) {
      const page=await browser.newPage({viewport:{width,height:810},hasTouch:width<500});
      const errors=[];
      page.on("pageerror",e=>errors.push(e.message));
      const url=new URL(base);
      url.searchParams.set("view",view);
      url.searchParams.set("step",step);
      await page.goto(url.href);
      await page.waitForFunction(()=>window.__ready);
      assert.equal(await page.inputValue("#ty"),field);
      assert.match(await page.textContent("#chemNote"),/H₂/);
      assert.equal(await page.evaluate(()=>RUNS[ST.run].frames[ST.i].s.step),+step);
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      const data=await download(page,"#trackCSV");
      const ref=new Map(read(path).map(r=>[r.step,r]));
      assert(Number.isNaN(data[0].h2_refresh_erg));
      assert(Number.isNaN(data[0].after_h2_per_work));
      for (const row of data.slice(1)) {
        const r=ref.get(row.step);
        const diff=r.h2_escaped_erg-r.h2_held_erg;
        assert.equal(row.h2_refresh_erg,diff);
        assert.equal(row.after_h2_per_work,r.flux_work ? (r.imbalance-diff)/Math.abs(r.flux_work) : NaN);
      }
      assert(await page.evaluate(()=>{
        const fields=["imbalance","flux_work","h2_escaped_erg","h2_held_erg"];
        const sample={imbalance:4,flux_work:-2,h2_escaped_erg:8,h2_held_erg:6};
        const a={...sample,h2_refresh_erg:1},b={...sample,h2_refresh_erg:NaN};
        addLineEnergy([...fields,"h2_refresh_erg"],[{s:a},{s:b}],[]);
        const c={...sample,flux_work:0},d={...sample,h2_held_erg:null};
        addLineEnergy(fields,[{s:c},{s:d}],[]);
        return a.h2_refresh_erg===1 && a.after_h2_per_work===1.5 &&
          [b.h2_refresh_erg,b.after_h2_per_work,c.after_h2_per_work,d.h2_refresh_erg,d.after_h2_per_work].every(Number.isNaN);
      }));
      assert.deepEqual(errors,[]);
      console.log(width,view,data.length-1,"steps checked");
      await page.close();
    }
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
