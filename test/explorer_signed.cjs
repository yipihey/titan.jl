// node test/explorer_signed.cjs URL_WITH_RUN
// Choose a frame with both flux directions, e.g. the z19 moving-bath run.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");

(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    await page.goto(process.argv[2]);
    await page.waitForFunction(()=>window.__ready);
    await page.selectOption("#xax","zone");
    for (const key of ["L","FcE","Gamma"]) {
      const result = await page.evaluate(key=>{
        const {ST,RUNS,PANELS,seek} = window.__ex;
        const frames = RUNS[ST.run].frames;
        const i = frames.findLastIndex(({f})=>f[key].some(v=>v<0) && f[key].some(v=>v>0));
        if (i<0) throw new Error("Need both signs of "+key);
        const values = frames[i].f[key];
        const k = PANELS.findIndex(p=>p.s==="struct" && p.c[0][0]===key);
        const g = document.querySelector("#pc"+k).getContext("2d");
        // Count the horizontal part of each zone step, excluding connectors
        // and axes. Inspect the actual dash pattern at stroke time.
        let x,y,count,negative=0,positive=0;
        const record = (method,fn)=>{g[method] = function(...args){
          fn(...args);
          return CanvasRenderingContext2D.prototype[method].apply(this,args);
        }};
        record("beginPath",()=>{count=0});
        record("moveTo",(a,b)=>{x=a;y=b});
        record("lineTo",(a,b)=>{if (x!==a && y===b) count++;x=a;y=b});
        record("stroke",()=>{
          if (Math.fround(g.lineWidth)!==Math.fround(1.8)) return;
          if (g.getLineDash().join()==="1.5,3") negative+=count;
          if (!g.getLineDash().length) positive+=count;
        });
        seek(i);
        for (const name of ["beginPath","moveTo","lineTo","stroke"]) delete g[name];
        const zone = document.querySelector("#zone");
        zone.value = values.findIndex(v=>v<0)+1;
        zone.dispatchEvent(new Event("input"));
        const text = document.querySelector("#profileValue"+k).textContent;
        return {negative,positive,expectedNeg:values.filter(v=>v<0).length,
                expectedPos:values.filter(v=>v>0).length,text};
      },key);
      assert.equal(result.negative,result.expectedNeg);
      assert.equal(result.positive,result.expectedPos);
      assert.match(result.text,/·  *-\d/);
      console.log(key,result.negative,"inward,",result.positive,"outward,",result.text);
    }
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
