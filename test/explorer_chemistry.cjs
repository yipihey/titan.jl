// node test/explorer_chemistry.cjs EXPLORER_URL_WITH_RUN sources.csv
const assert = require("node:assert/strict");
const {readFileSync} = require("node:fs");
const {chromium} = require("playwright");

(async()=>{
  const [url,file] = process.argv.slice(2);
  const [header,...rows] = readFileSync(file,"utf8").trim().split("\n");
  const keys = header.split(",").slice(2);
  assert.equal(keys.length,7);
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready && !document.getElementById("h2rates").hidden);
    const count = await page.evaluate(({keys,rows})=>{
      const {ST,RUNS,seek,PANELS} = window.__ex;
      const frames = RUNS[ST.run].frames;
      let n=0;
      for (const fr of frames) for (let j=0;j<fr.n;j++) {
        const [step,zone,...values] = rows[n++].split(",").map(Number);
        if (step!==fr.s.step || zone!==j+1) throw Error("Wrong frame or shell");
        keys.forEach((k,i)=>{
          // Half a Float32 ulp relative to the leading binary digit.
          if (!Number.isFinite(fr.f[k][j]) || Math.abs(values[i]-fr.f[k][j])>2**-24*Math.abs(values[i]))
            throw Error(k+" differs at "+step+"/"+zone);
        });
      }
      const panels = PANELS.filter(p=>p.c.some(([key])=>keys.includes(key)));
      if (panels.length!==2 || !panels.every(p=>p.abs && p.log)) throw Error("Missing signed panels");
      seek(frames.length-1);
      return n;
    },{keys,rows});
    assert.equal(count,rows.length);
    for (const key of keys) {
      await page.selectOption("#field",key);
      const sample = await page.evaluate(key=>{
        const {ST,RUNS} = window.__ex;
        const f = RUNS[ST.run].frames[ST.i];
        const zone = +document.querySelector("#zone").value;
        return [document.querySelector("#sample").textContent,f.f[key][zone-1].toPrecision(9)];
      },key);
      assert.equal(sample[0],sample[1],key);
    }
    console.log(count*keys.length,"rates agree to 24 significant binary digits and all seven probes match");
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1});
