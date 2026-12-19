// node test/explorer_parcel.cjs URL_WITH_RUN REPLAY_DIRECTORY [PRESSURE_BUDGET_CSV]
// node test/explorer_parcel.cjs URL_WITH_RUN STAR_CSV --stellar
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const [url,root,budget] = process.argv.slice(2);
const stellar = budget==="--stellar";
const data = fs.readFileSync(stellar ? root : path.join(root,"face.csv"),"utf8").trim().split("\n");
const names = data.shift().split(",");
const records = data.map(row=>Object.fromEntries(row.split(",").map((v,i)=>[names[i],+v])));
if (stellar) {
  // Use the acceleration equation and gravity to recover the density
  // contrast independently of the native delta * theta calculation.
  for (const r of records) {
    const drive = r.a*r.a*r.sup/r.ell, loss = 2*r.a*r.U*r.speed/r.ell;
    r.drive = 4*drive/r.g;
    r.loss = 4*loss/r.g;
    r.buoyancy = drive-loss;
    r.deficit = 4*r.buoyancy/r.g;
    r.theta = r.deficit/r.delta;
    r.renewal = 2*r.speed/r.ell;
    r.radiative = 4*r.a*r.U/r.ell;
  }
}
const expected = stellar ? records.filter(r=>r.zone===1) : records;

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
    if (stellar) {
      const fields = ["speed","flux","theta","drive","loss","buoyancy","deficit","renewal","radiative"];
      const values = await page.evaluate(keys=>RUNS[ST.run].frames.flatMap(({s,f,n})=>
        Array.from({length:n-1},(_,k)=>[s.step,k+1,...keys.map(key=>f["parcel_"+key][k])])),fields);
      assert.equal(values.length,records.length);
      for (const [i,r] of records.entries()) {
        assert.deepEqual(values[i],[r.step,r.zone,...fields.map(key=>Math.fround(r[key]))]);
      }
      await page.selectOption("#ty","centre_parcel_renewal");
      assert.match(await page.textContent("#chemNote"),/half a mixing length/);
      await page.selectOption("#ty","centre_parcel_radiative");
      assert.match(await page.textContent("#chemNote"),/steady mixing-length/);
      console.log("native parcel fields matched",records.length*fields.length);
    } else {
      assert.match(await page.textContent("#origin"),/Parcel replay of .*contrast SHA-256/);
    }
    let refPressure;
    if (budget && !stellar) {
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
    if (refPressure) assert.equal(+rows[refPressure[0]-1].split(",")[header.indexOf("parcel_q_outer")],refPressure[1]);
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    assert.deepEqual(errors,[]);
    console.log("mobile parcel samples, missing surface and CSV",sample.length,sample.at(-1));
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
