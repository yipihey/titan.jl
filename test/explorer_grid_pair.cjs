// Exercise an explicit pair across a gap in the numbering, at equal physical times.
const assert=require("node:assert/strict");
const {chromium}=require("playwright");
const {download}=require("./explorer_numeric_csv.cjs");
(async()=>{
  const browser=await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>{errors.push(e.message);console.error(e.message)});
    await page.goto(process.argv[2]+"?run=run113&compare=run108&view=gravity-deficit&step=10&zone=144");
    await page.waitForFunction(()=>window.__ready,null,{timeout:60000});
    for(const [id,value] of Object.entries({run:"run113",ovr:"run108",mtch:"time_s",field:"gravity_deficit_est",zone:"144"})){
      assert.equal(await page.inputValue("#"+id),value,id);
    }
    const ids=await page.locator("#run option").evaluateAll(opts=>opts.map(o=>o.value));
    assert(ids.includes("run110") && !ids.includes("run111"));
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    await page.evaluate(()=>refresh());
    const rows=await download(page,"#profileCSV");
    assert.equal(rows.length,233);
    assert.equal(rows[0].step,10);
    assert(await page.isEnabled("#shellCSV"),await page.innerText("#shellValues"));
    const pair=await download(page,"#shellCSV");
    assert.deepEqual(pair.map(r=>[r.step,r.first_zone,r.last_zone,r.offset_s]),[[10,144,144,0],[10,130,130,0]]);
    assert(Math.abs(pair[0].mass_mean_T_K/10**rows[143].logT-1)<1e-12);
    assert.equal(pair[1].inner_Rsun,pair[0].inner_Rsun);
    assert.equal(pair[1].outer_Rsun,pair[0].outer_Rsun);
    await page.goto(process.argv[2]+"?run=run108&compare=run113&view=gravity-deficit&step=10&zone=130");
    await page.waitForFunction(()=>window.__ready,null,{timeout:60000});
    const [file]=await Promise.all([page.waitForEvent("download"),page.click("#shellCSV")]);
    const csv=require("node:fs").readFileSync(await file.path(),"utf8");
    const reverse=require("./explorer_numeric_csv.cjs").read(await file.path());
    assert.deepEqual(reverse.map(r=>[r.step,r.first_zone,r.last_zone,r.offset_s]),[[10,130,130,0],[10,143,144,0]]);
    for(const [i,row] of reverse.entries()){
      const name=i===0?"run108":"run113";
      const entry=(await (await page.request.get(process.argv[2]+"data/runs.json")).json()).runs.find(r=>r.name===name);
      assert(csv.split("\n")[1+i].startsWith(`"${name}","${entry.source_id}","${entry.provenance_id}",`));
      // HDF5 reference on these nearly uniform startup shells, rounded log profiles.
      assert(Math.abs(row.mass_mean_T_K/174.823529896-1)<1e-6);
      assert(Math.abs(row.volume_mean_rho_g_cm3/3.4080655531e-21-1)<3e-6);
    }
    console.log("reverse",reverse[1].first_zone,reverse[1].last_zone,reverse[1].mass_mean_T_K);
    assert.deepEqual(errors,[]);
    console.log("mobile grid pair",ids,rows.length,rows[0].step);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1});
