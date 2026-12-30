// node test/explorer_velocity.cjs REPLAY/export checked.csv
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const {download,read} = require("./explorer_numeric_csv.cjs");
const [root,csv] = process.argv.slice(2);
const expected = read(csv);
const meta = JSON.parse(fs.readFileSync(root+"/frames.json","utf8"));
const raw = fs.readFileSync(root+"/frames.f32");
const {frames,fields} = meta;
assert.deepEqual(fields.slice(-2).map(f=>f[0]),["mom_mass_term","mom_du_dt"]);
assert.equal(frames.length,2);
const n = frames[0].n;
const stride = (fields.length-2)*n*4;
const legacy = {...meta,fields:fields.slice(0,-2),frames:frames.map((f,i)=>({...f,off:i*stride}))};
const old = Buffer.concat(frames.map(f=>raw.subarray(f.off,f.off+stride)));
(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    page.setDefaultTimeout(10000);
    const errors=[];
    page.on("pageerror",e=>{errors.push(e.message);console.error(e.stack)});
    await page.route("**/*",r=>{
      const path=new URL(r.request().url()).pathname;
      if(path==="/") return r.fulfill({path:"explorer/index.html",contentType:"text/html"});
      if(path.endsWith("runs.json")) return r.fulfill({json:{runs:["run1","run2"].map(name=>({name,frames:2,nz:n,step:205,perf:false,status:"done"}))}});
      const archived=path.includes("/run2/");
      if(path.endsWith("frames.json")) return r.fulfill({json:archived?legacy:meta});
      if(path.endsWith("frames.f32")) return r.fulfill({body:archived?old:raw});
      return r.fulfill({status:404});
    });
    await page.goto("http://localhost/?run=run1&step=205");
    await page.waitForFunction(()=>window.__ready);
    const k=await page.evaluate(()=>window.__ex.PANELS.findIndex(p=>p.need.includes("mom_du_dt")));
    assert(k>=0);
    for(const [i,step] of [[1,205],[0,189]]){
      await page.evaluate(i=>{window.__ex.setTab("dyn");window.__ex.seek(i)},i);
      await page.locator("#pcard"+k).waitFor({state:"visible"});
      assert((await page.textContent("#pd"+k)).includes("dM/dt"));
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      await page.selectOption("#field","mom_du_dt");
      const rows=await download(page,"#profileCSV");
      const ref=expected.filter(r=>r.step===step);
      assert.equal(rows.length,n);
      assert.equal(ref.length,n-1);
      const probe=ref.find(r=>r.mom_du_dt*r.mom_net<0) || ref[Math.floor(n/2)];
      await page.fill("#zone",String(probe.zone));
      const text=await page.textContent("#profileValue"+k);
      assert(text.includes("zone "+probe.zone+" "),text);
      for(const [key,title] of [["mom_mass_term","mass correction"],["mom_du_dt","∂u/∂t"]]){
        const value=probe[key];
        assert(Math.abs(value)>0 && Math.abs(value)<1e-3);
        assert(text.includes(title+" "+value.toExponential(2)),text);
      }
      for(const r of ref){
        const sample=rows[r.zone-1];
        assert.equal(sample.step,step);
        for(const key of ["mom_mass_term","mom_du_dt","mom_net"]) assert.equal(sample[key],r[key]);
      }
      assert(Number.isNaN(rows.at(-1).mom_du_dt));
    }
    await page.selectOption("#run","run2");
    await page.waitForFunction(()=>window.__ex.ST.run==="run2" && window.__ex.RUNS.run2?.frames?.length===2);
    await page.locator("#pcard"+k).waitFor({state:"hidden"});
    assert.equal(await page.locator('#field option[value="mom_du_dt"]').count(),0);
    assert.deepEqual(errors,[]);
    console.log("Verified fixed-face panel, two mobile exports and legacy layout",n);
  } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
