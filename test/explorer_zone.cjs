// node test/explorer_zone.cjs URL MANAGED_RUN
// Point the URL at the same fully sampled cloud run, live or archived.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const [url,root] = process.argv.slice(2);
const read = name => fs.readFileSync(path.join(root,"export",name));

(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    page.on("console",m=>{if(m.type()==="error") errors.push(m.text());});
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    await page.selectOption("#tx","step");
    await page.fill("#zone","0");
    assert(await page.isDisabled("#trackZone"));
    await page.fill("#zone","2");
    for (const field of ["logT","cv_heat"]) {
      await page.selectOption("#field",field);
      await page.tap("#trackZone");
      assert.equal(await page.inputValue("#ty"),"@zone");
      const title = "Zone 2 · "+field;
      assert.equal(await page.textContent("#trh"),title);
      assert.match(await page.textContent("#zoneNote"),/zone number stays fixed/);
      await page.fill("#zone","1");
      // A missing shell produces a gap even when the probe has since moved.
      const gap = await page.evaluate(async field=>{
        const {RUNS,ST,refresh,seek}=window.__ex, run=RUNS[ST.run];
        seek(0);
        run.frames[0].f[field]=run.frames[0].f[field].slice(0,1);
        seek(0);
        const chart=document.querySelector("#track");
        const gap=Number.isNaN(chart._map.xs[0]) && Number.isFinite(chart._map.xs[1]);
        run.v="force-refresh";
        await refresh();
        return gap && Number.isFinite(chart._map.xs[0]);
      },field);
      assert(gap);
      assert.equal(await page.textContent("#trh"),title);
      const [file]=await Promise.all([page.waitForEvent("download"),page.click("#trackCSV")]);
      const [header,...rows]=fs.readFileSync(await file.path(),"utf8").trim().split("\r\n");
      const keys=JSON.parse("["+header+"]"), col=keys.indexOf("zone_2_"+field);
      assert(col>=0);
      const meta=JSON.parse(read("frames.json")), buf=read("frames.f32");
      const j=meta.fields.findIndex(([k])=>k===field);
      assert(j>=0 && rows.length>=2 && rows.length<=meta.frames.length);
      for (const [i,row] of rows.entries()) {
        const f=meta.frames[i], cells=row.split(",");
        assert.equal(Number(cells[keys.indexOf("step")]),f.s[meta.scalars.indexOf("step")]);
        const v=f.n<2 ? NaN : buf.readFloatLE(f.off+4*(j*f.n+1));
        assert.equal(cells[col],Number.isFinite(v)?(Object.is(v,-0)?"-0":String(v)):"",field+" at "+i);
      }
      assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      await page.selectOption("#ty","T_c");
      assert(await page.isHidden("#zoneNote"));
      await page.fill("#zone","2");
      console.log(title,rows.length,"frames verified");
    }
    assert.deepEqual(errors,[]);
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
