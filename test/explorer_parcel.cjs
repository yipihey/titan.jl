// node test/explorer_parcel.cjs URL_WITH_RUN REPLAY_DIRECTORY [PRESSURE_BUDGET_CSV]
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const [url,root,budget] = process.argv.slice(2);
const data = fs.readFileSync(path.join(root,"face.csv"),"utf8").trim().split("\n");
const names = data.shift().split(",");
const expected = data.map(row=>Object.fromEntries(row.split(",").map((v,i)=>[names[i],+v])));

(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(e.message));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const sample = await page.evaluate(()=>{
      const {ST,RUNS,seek}=window.__ex;
      const frames = RUNS[ST.run].frames;
      seek(frames.length-1);
      return frames.map(({s,f,n})=>[s.step,s.centre_parcel_deficit,s.centre_parcel_flux,
        f.parcel_theta[0],Number.isNaN(f.parcel_deficit[n-1])]);
    });
    assert.deepEqual(sample,expected.map(r=>[r.step,Math.fround(r.deficit),Math.fround(r.flux),Math.fround(r.theta),true]));
    await page.selectOption("#ty","centre_parcel_deficit");
    await page.selectOption("#tx","recent_s");
    assert.match(await page.textContent("#chemNote"),/constant pressure/);
    await page.selectOption("#field","parcel_deficit");
    await page.fill("#zone","1");
    assert.equal(+(await page.textContent("#sample")), +Math.fround(expected.at(-1).deficit).toPrecision(9));
    assert.match(await page.textContent("#origin"),/Parcel replay of .*contrast SHA-256/);
    let refPressure;
    if (budget) {
      const lines = fs.readFileSync(budget,"utf8").trim().split("\n");
      const keys = lines.shift().split(",");
      const refs = lines.map(row=>Object.fromEntries(row.split(",").map((v,i)=>[keys[i],+v])));
      const face = refs[0].face;
      const values = await page.evaluate(k=>RUNS[ST.run].frames.map(({s,f})=>
        [s.step,f.parcel_q_inner[k-1],f.parcel_q_outer[k-1]]),face);
      assert.deepEqual(values,refs.map(r=>[r.step, Math.fround(r.full_inner), Math.fround(r.full_outer)]));
      await page.selectOption("#field","parcel_q_outer");
      await page.fill("#zone",String(face));
      assert.equal(+(await page.textContent("#sample")), +values.at(-1)[2].toPrecision(9));
      refPressure = [face,values.at(-1)[2]];
      console.log("verified pressure fractions on both sides",values.length,values.at(-1));
    }
    await page.fill("#zone","100");
    assert.equal(await page.textContent("#sample"),"Unavailable");
    const pending = page.waitForEvent("download");
    await page.tap("#profileCSV");
    const rows = fs.readFileSync(await (await pending).path(),"utf8").trimEnd().split(/\r?\n/);
    const header = rows.shift().replaceAll('"',"").split(",");
    assert.equal(+rows[0].split(",")[header.indexOf("parcel_flux")],sample.at(-1)[2]);
    assert.equal(rows.at(-1).split(",")[header.indexOf("parcel_deficit")],"");
    if (budget) assert.equal(+rows[refPressure[0]-1].split(",")[header.indexOf("parcel_q_outer")],refPressure[1]);
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    assert.deepEqual(errors,[]);
    console.log("mobile parcel samples, missing surface and CSV",sample.length,sample.at(-1));
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
