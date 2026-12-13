// node test/explorer_abn02.cjs URL_OF_RED_RUN [screenshot directory or ""] [optional z19 run ID]
const {chromium} = require("playwright");
const assert = require("node:assert/strict");
const [url, dir] = process.argv.slice(2);
(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true,colorScheme:"dark"});
    page.setDefaultTimeout(8000);
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    const view = new URL(url);
    view.searchParams.set("view","abn02");
    await page.goto(view.href);
    await page.waitForFunction(()=>window.__ready);
    const key=view.searchParams.get("run");
    assert.equal(await page.inputValue("#run"),key);
    assert.equal(await page.inputValue("#frame"),"0");
    assert.equal(await page.inputValue("#xax"),"logm");
    assert.match(await page.textContent("#abnPoints"),/red dotted.*14,256.*19,987.*19,667/);
    const values = await page.evaluate(()=>{
      const {ST,RUNS,PANELS,drawAll} = window.__ex, R=RUNS[ST.run];
      const counts = {}, f = R.frames[0].f;
      if (f.logT[Number(document.querySelector("#zone").value)-1]!==Math.max(...f.logT))
        throw Error("Probe did not select the peak");
      const ctx=CanvasRenderingContext2D.prototype, arc=ctx.arc;
      ctx.arc=function(x,y,r,...rest) {
        const panel=PANELS[Number(this.canvas.id.replace(/^pc/,""))];
        if (panel && r===2.5) counts[panel.c[0][0]]=(counts[panel.c[0][0]]||0)+1;
        return arc.call(this,x,y,r,...rest);
      };
      try { drawAll(); } finally {ctx.arc=arc;}
      return {counts,step:R.frames[0].s.step,infall:f.u.every(v=>v<0),peak:10**Math.max(...f.logT),
        outside:10**f.logT.at(-1),fits:document.documentElement.scrollWidth<=innerWidth};
    });
    assert.equal(values.counts.u,47);
    assert.equal(values.counts.logT,44);
    assert.equal(values.counts.xHp,39);
    assert.equal(values.step,0);
    assert(values.infall && values.peak>1100 && values.outside<900 && values.fits);
    if (dir) for (const [k,name] of [[2,"temperature"],[4,"velocity"]])
      await page.locator("#pcard"+k).screenshot({path:dir+"/"+key+"-"+name+".png"});
    await page.tap("#abnRadius");
    assert.equal(await page.inputValue("#xax"),"logr");
    assert.match(await page.textContent("#abnPoints"),/Figure 2A.*1.22.*Figure 2B/);
    const countRadial = ()=>page.evaluate(()=>{
      const {drawAll} = window.__ex;
      const ctx=CanvasRenderingContext2D.prototype, arc=ctx.arc, rect=ctx.strokeRect;
      let density=0,mass=0;
      ctx.arc=function(x,y,r,...args){
        if (this.canvas.id==="pc3" && r===2.5 && Number.isFinite(x+y)) density++;
        return arc.call(this,x,y,r,...args);
      };
      ctx.strokeRect=function(x,y,w,h){
        if (this.canvas.id==="pc3" && w===5 && h===5 && Number.isFinite(x+y)) mass++;
        return rect.call(this,x,y,w,h);
      };
      try { drawAll(); } finally {ctx.arc=arc;ctx.strokeRect=rect;}
      return {density,mass,fits:document.documentElement.scrollWidth<=innerWidth};
    });
    assert.deepEqual(await countRadial(),{density:49,mass:52,fits:true});
    if (dir) await page.locator("#pcard3").screenshot({path:dir+"/"+key+"-density.png"});
    await page.selectOption("#xax","zone");
    assert(await page.isHidden("#abnPoints"));
    await page.tap("#abnInitial");
    assert(await page.isVisible("#abnPoints"));
    await page.evaluate(()=>window.__ex.refresh());
    assert.equal(await page.inputValue("#frame"),"0");
    if (await page.isVisible("#abnNext")) {
      view.searchParams.set("view","abn02-next");
      await page.goto(view.href);
      await page.waitForFunction(()=>window.__ready);
      const step = await page.inputValue("#frame");
      assert.equal(step,await page.getAttribute("#frame","max"));
      assert.match(await page.textContent("#abnPoints"),/third dashed.*300,000 yr.*No extrapolation/);
      await page.evaluate(()=>window.__ex.seek(0));
      assert.match(await page.textContent("#abnPoints"),/300,000 yr earlier/);
      await page.tap("#abnNext");
      assert.match(await page.textContent("#abnPoints"),/red dotted/);
      await page.tap("#abnRadius");
      await page.tap("#abnNext");
      assert.deepEqual(await countRadial(),{density:57,mass:62,fits:true});
      await page.evaluate(()=>window.__ex.refresh());
      assert.equal(await page.getAttribute("#abnNext","aria-pressed"),"true");
      await page.tap("#abnInitial");
      assert.equal(await page.getAttribute("#abnNext","aria-pressed"),"false");
      if (process.argv[4]) {
        view.searchParams.set("run",process.argv[4]);
        view.searchParams.set("view","abn02-next-density");
        await page.goto(view.href);
        await page.waitForFunction(()=>window.__ready);
        assert.match(await page.textContent("#abnPoints"),/red dotted.*9,000,000 yr.*Figure 2A/);
        assert.deepEqual(await countRadial(),{density:49,mass:52,fits:true});
      }
    } else if (process.argv[4]) throw Error("Expected a next output");
    assert.deepEqual(errors,[]);
    console.log(key,values);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
