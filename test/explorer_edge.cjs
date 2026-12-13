// Use a fresh seven-group z19 run as run1 and a six-group control as run2.
const assert=require("node:assert/strict");
const fs=require("node:fs");
const path=require("node:path");
const {chromium}=require("playwright");
const [url,root]=process.argv.slice(2);
const data=JSON.parse(fs.readFileSync(path.join(root,"export/frames.json")));
const bytes=fs.readFileSync(path.join(root,"export/frames.f32"));
const edges=JSON.parse(fs.readFileSync(path.join(root,"config.toml"),"utf8")
  .match(/^edges_ev = (.*)$/m)[1]);
assert.equal(edges.length,6);

async function verify(browser,width){
  const page=await browser.newPage({viewport:{width,height:812},isMobile:width<500,hasTouch:width<500});
  const errors=[];
  page.on("pageerror",err=>errors.push(String(err)));
  await page.goto(url+"?run=run1");
  await page.waitForFunction(()=>window.__ready&&window.__ex.RUNS.run1?.frames.length);
  const result=await page.evaluate(async()=>{
    const {RUNS,ST,PANELS,seek}=window.__ex;
    seek(0);
    await toggleCmp("run2",true);
    const p=PANELS.find(p=>p.grp==="logE");
    return {legend:document.querySelector("#mgkey").textContent,
      overflow:document.documentElement.scrollWidth>innerWidth,
      present:p.c.filter(e=>entPresent(RUNS[ST.run],e)).map(e=>e[0]),
      matching:sameBands(RUNS.run1,RUNS.run1),mixed:sameBands(RUNS.run1,RUNS.run2)};
  });
  assert.equal(result.overflow,false);
  assert(result.matching&&!result.mixed);
  assert(result.legend.includes("Group overlays omitted"));
  assert.deepEqual(result.present,Array.from({length:7},(_,i)=>"logE_"+(i+1)));
  for (const [i,name] of ["subHI","HI","HeI","HeII"].entries())
    assert(result.legend.includes("g"+(i+4)+" "+name+" "+edges[i+2]+"–"+(edges[i+3]??"∞")+" eV"),result.legend);
  await page.evaluate(()=>window.__ex.seek(window.__ex.RUNS.run1.frames.length-1));
  const [download]=await Promise.all([page.waitForEvent("download"),page.click("#profileCSV")]);
  const [header,...rows]=fs.readFileSync(await download.path(),"utf8").trim().split(/\r?\n/);
  const columns=JSON.parse("["+header+"]");
  const n=data.frames.at(-1).n;
  assert.equal(rows.length,n);
  for (const key of result.present) {
    const j=data.fields.findIndex(([k])=>k===key);
    const q=columns.indexOf(key);
    assert(j>=0&&q>=0);
    for (const [k,row] of rows.entries()) {
      const off=bytes.length-4*n*data.fields.length+4*(n*j+k);
      assert.equal(Number(row.split(",")[q]),bytes.readFloatLE(off),key+" at zone "+(k+1));
    }
  }
  assert.deepEqual(errors,[]);
  console.log(width,"px, verified seven group labels and",7*n,"profile values");
  await page.close();
}
(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try { for (const width of [375,1280]) await verify(browser,width); }
  finally { await browser.close(); }
})();
