// Compare the adjacent-face reconstruction to checkpoint radiation and
// (when supplied) convection at the two faces bracketing the switch.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const {download} = require("./explorer_numeric_csv.cjs");

(async()=>{
  const [base,file,path,html]=process.argv.slice(2);
  const [header,...lines]=fs.readFileSync(file,"utf8").trim().split(/\r?\n/);
  const rows=lines.filter(line=>line.startsWith(path+",")).map(line=>{
    const vals=line.split(",");
    return Object.fromEntries(header.split(",").map((key,i)=>[key,Number(vals[i])]));
  });
  const jump=rows.find((s,i)=>i>0 && rows[i-1].face!==s.face);
  assert(jump);
  const target=new URL(base);
  target.searchParams.set("view","photosphere-step");
  target.searchParams.set("step",jump.step);
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--num-raster-threads=1"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(String(e)));
    if (html) await page.route(target.href,route=>route.fulfill({path:html,contentType:"text/html"}));
    await page.goto(target.href);
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#ty"),"L_ph_fixed",errors.join("\n"));
    assert.equal(await page.evaluate(()=>RUNS[ST.run].frames[ST.i].s.step),jump.step);
    assert(await page.evaluate(()=>{
      const R=RUNS[ST.run];
      const breaks=photoBreaks(R,"L_ph");
      if (!breaks.has(ST.i) || photoBreaks(R,"L_ph_fixed")) return false;
      const calls=[];
      const ctx={save(){},restore(){},beginPath(){},stroke(){},fill(){},
        moveTo:x=>calls.push("M"+x),lineTo:x=>calls.push("L"+x),arc:x=>calls.push("P"+x)};
      line(ctx,[0,1,2],[6,7,1],x=>x,y=>y,"red",false,1,new Set([2]));
      return calls.join()==="M0,L1,M2,P1,P2";
    }));
    const table=new Map((await download(page,"#trackCSV")).map(s=>[s.step,s]));
    const channels=header.includes("L_conv_face_") ? ["L","L_conv"] : ["L"];
    for (const channel of channels) {
      const prefix=channel+"_ph";
      for (let i=1;i<rows.length;i++) {
        const a=rows[i-1], b=rows[i], s=table.get(b.step);
        const key=channel+"_face_"+Math.max(a.face,b.face);
        const fixed=b[key]-a[key], change=b[prefix]-a[prefix];
        const error=s[prefix+"_error"];
        assert.equal(s[prefix+"_change"],change);
        assert(Math.abs(s[prefix+"_fixed"]-fixed)<=error);
        assert(Math.abs(s[prefix+"_shift"]-(change-fixed))<=error);
        if (a.face===b.face) assert.equal(error,0);
        else console.log(path,b.step,channel,change,fixed,change-fixed,error);
      }
      for (const part of ["change","fixed","shift"]) {
        const key=prefix+"_"+part;
        await page.tap('[data-phot="'+key+'"]');
        assert.equal(await page.inputValue("#ty"),key);
        assert.match(await page.textContent("#chemNote"),/Rosseland/);
        assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      }
    }
    assert(await page.evaluate(()=>{
      const sample=(step,r_ph,L_ph)=>({s:{step,r_ph,L_ph,time_s:step,time_lo_s:0,dt_s:1},
        f:{L:[1,4,6],logr_o:[0,1,2]}});
      const frames=[sample(0,1,3),sample(1,10,7),sample(2,1,3),sample(3,100,8),
                    sample(5,100,8),sample(6,10,4),sample(7,100,8)];
      frames[5].f.L[2]=NaN;
      photosphereHistory(frames);
      for (const frame of frames) frame.s.L_conv_ph=frame.s.L_ph;
      photosphereHistory(frames,"L_conv_ph","L_conv");
      const [a,b,c,d,e,f,g]=frames.map(fr=>fr.s);
      return Number.isNaN(b.L_conv_ph_fixed) && b.L_conv_ph_change===4 &&
        Number.isNaN(a.L_ph_change) && b.L_ph_fixed===2 && b.L_ph_shift===2 &&
        c.L_ph_fixed===-2 && c.L_ph_shift===-2 && d.L_ph_change===5 &&
        Number.isNaN(d.L_ph_fixed) && Number.isNaN(e.L_ph_change) &&
        Number.isNaN(f.L_ph_shift) && Number.isNaN(g.L_ph_fixed);
    }));
    if (channels.includes("L_conv")) {
      target.searchParams.set("view","photosphere-convection");
      if (html) await page.route(target.href,route=>route.fulfill({path:html,contentType:"text/html"}));
      await page.goto(target.href);
      await page.waitForFunction(()=>window.__ready);
      assert.equal(await page.inputValue("#ty"),"L_conv_ph_fixed");
      assert.equal(await page.evaluate(()=>RUNS[ST.run].frames[ST.i].s.step),jump.step);
    }
    assert.deepEqual(errors,[]);
    console.log(path,rows.length-1,"intervals verified");
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
