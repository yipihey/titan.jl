// Pass URL, run ID and the checked --explorer CSV. The live run must
// have at least one later frame without an attached optical depth.
const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const fs=require("node:fs");
const [base,run,file]=process.argv.slice(2);
const url=new URL(base);
url.searchParams.set("run",run);
url.searchParams.set("view","h2-depth");
const id="sha256_"+require("node:crypto").createHash("sha256").update(fs.readFileSync(file)).digest("hex");
function read(path) {
  const lines=fs.readFileSync(path,"utf8").trim().replaceAll('"','').split(/\r?\n/);
  const keys=lines.shift().split(",");
  return lines.map(line=>Object.fromEntries(line.split(",").map((v,i)=>[keys[i],v])));
}
const ref=read(file);
const keys=["tau","abs_bound","above_one","possible_thick","line","bound_line","wavelength_um",
  "vu","Ju","vl","Jl","transitions","spontaneous_erg_s","escape_erg_s"];
(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const p=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    p.on("pageerror",e=>errors.push(String(e)));
    await p.goto(url.href);
    await p.waitForFunction(()=>window.__ready);
    assert.equal(await p.inputValue("#run"),run);
    assert.equal(await p.inputValue("#ty"),"@depth");
    const end=ref.length-1;
    assert.equal(+await p.inputValue("#frame"),end);
    const onset=ref.findIndex(row=>+row.above_one>0);
    assert(onset>0);
    const range=await p.textContent("#depthRange");
    assert(range.includes("τ ≥ 1 at step "+onset+"."));
    assert(range.includes("Verified through step "+end+"."));
    const plot=p.locator("#track");
    await plot.scrollIntoViewIfNeeded();
    const r=await plot.boundingBox();
    for(const i of new Set([0,Math.max(0,onset-6),Math.max(0,onset-5),onset-1,onset,end-1,end,end+1])) {
      const x=r.x+await plot.evaluate((cv,i)=>cv._map.A.X(i),i);
      await p.mouse.move(x,r.y+25);
      const text=await p.textContent("#trv");
      assert(text.startsWith("step "+i+" ·"),text);
      if (i<=end) {
        assert(text.includes("τ "+Number(ref[i].tau).toPrecision(6)),text);
        assert(text.includes("bound "+Number(ref[i].abs_bound).toPrecision(6)),text);
        const {wavelength_um,vu,Ju,vl,Jl}=ref[i];
        assert(text.includes(Number(wavelength_um).toPrecision(5)+" μm ("+
          vu+","+Ju+") → ("+vl+","+Jl+")"),text);
      } else assert.match(text,/no H₂ depth replay/);
      assert.equal((await plot.boundingBox()).y,r.y);
      assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      if(i===onset) {
        await p.touchscreen.tap(x,r.y+25);
        assert.equal(await p.inputValue("#frame"),String(onset));
      }
    }
    if(await p.locator("#irCompare").isVisible()) {
      await p.tap("#irCompare");
      assert.equal(await p.inputValue("#ty"),"@hd");
    } else {
      await p.selectOption("#ty","depth_replay_tau");
    }
    await p.tap("#depthCompare");
    assert.equal(await p.inputValue("#ty"),"@depth");
    for(const key of keys) {
      await p.selectOption("#ty","depth_replay_"+key);
      assert.match(await p.textContent("#chemNote"),/saved H₂ populations/);
    }
    const download=p.waitForEvent("download");
    await p.tap("#trackCSV");
    const data=read(await (await download).path());
    assert(data.length>ref.length);
    for (const [i,row] of data.entries()) {
      assert.equal(+row.step,i);
      assert.equal(row.depth_replay_id,ref[i]?id:"");
      for (const key of keys) {
        const value=row["depth_replay_"+key];
        if(!ref[i]) assert.equal(value,"");
        else {
          assert.notEqual(value,"");
          assert.equal(+value,+ref[i][key]);
        }
      }
    }
    assert.deepEqual(errors,[]);
    console.log(run,ref.length*keys.length,"verified H₂ values,",data.length,"frames, mobile seek, hover and CSV passed");
  } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
