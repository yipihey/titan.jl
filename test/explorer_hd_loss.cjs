// node test/explorer_hd_loss.cjs BASE_URL RUN_ID spectrum.csv
const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const fs=require("node:fs");
const [base,run,file]=process.argv.slice(2);
const url=new URL(base);
url.searchParams.set("run",run);
url.searchParams.set("view","cooling");
const hash=require("node:crypto").createHash("sha256").update(fs.readFileSync(file)).digest("hex");
function rows(path) {
  const lines=fs.readFileSync(path,"utf8").trim().replaceAll('"','').split(/\r?\n/);
  const header=lines.shift().split(",");
  return lines.map(line=>Object.fromEntries(line.split(",").map((v,i)=>[header[i],v])));
}
const ref=rows(file);
const keys=["HD_erg_g_s","H2_erg_g_s","other_exchange_loss_erg_g_s","compression_erg_g_s","gas_total_erg_g_s"];
(async()=>{
  const browser=await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--disable-background-networking"]});
  try {
    const p=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    p.setDefaultTimeout(15000);
    const errors=[];
    p.on("pageerror",e=>errors.push(String(e)));
    await p.goto(url.href);
    await p.waitForFunction(()=>window.__ready);
    assert.equal(await p.inputValue("#run"),run);
    assert.equal(await p.inputValue("#ty"),"@cooling");
    assert.equal(await p.inputValue("#frame"),String(ref.length));
    assert.match(await p.textContent("#coolingRange"),new RegExp("step "+ref.length+"\\."));
    const plot=p.locator("#track");
    await plot.scrollIntoViewIfNeeded();
    const rect=await plot.boundingBox();
    for (const step of [0,1,55,56,69,ref.length+1]) {
      const x=await plot.evaluate((cv,k)=>cv._map.A.X(k),step);
      await p.mouse.move(rect.x+x,rect.y+40);
      const label=await p.textContent("#trv");
      assert.match(label,new RegExp("^step "+step+" ·"));
      assert.match(label,step>0 && step<=ref.length ? /HD .*H₂ .*work/ : /no cooling replay/);
      assert.equal((await plot.boundingBox()).y,rect.y);
      if (step===56) {
        await p.mouse.click(rect.x+x,rect.y+40);
        assert.equal(await p.inputValue("#frame"),"56");
      }
      assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    }
    for (const key of keys) {
      await p.selectOption("#ty","ir_replay_"+key);
      assert.match(await p.textContent("#chemNote"),/Shell 1/);
    }
    const download=p.waitForEvent("download");
    await p.tap("#trackCSV");
    const data=rows(await (await download).path());
    assert(data.length>ref.length+1);
    for (const [i,row] of data.entries()) {
      const sample=ref[i-1];
      assert.equal(Number(row.step),i);
      assert.equal(row.ir_replay_id,sample?"sha256_"+hash:"");
      for (const key of keys) {
        const value=row["ir_replay_"+key];
        if (sample) {
          assert.notEqual(value,"");
          assert.equal(Number(value),Number(sample[key]));
        } else assert.equal(value,"");
      }
    }
    assert.deepEqual(errors,[]);
    console.log(run,ref.length*keys.length,"rates,",data.length,"frames, mobile hover, seek and CSV passed");
  } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
