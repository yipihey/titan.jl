// node test/explorer_cloud_live.cjs URL_WITH_RUN MANAGED_RUN
// Keep the mobile viewer at its latest frame through two actual updates.
const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const fs=require("node:fs");
const path=require("node:path");
const [url,root]=process.argv.slice(2);
const id=new URL(url).searchParams.get("run");
const digest=require("node:crypto").createHash("sha256")
  .update(fs.readFileSync(path.join(root,"provenance.json"))).digest("hex");

(async()=>{
  const browser=await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--disable-background-networking"]});
  try {
    const p=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    p.on("pageerror",e=>errors.push(String(e)));
    await p.goto(url);
    await p.waitForFunction(()=>window.__ready);
    let last=-1;
    for (let i=0;i<3;i++) {
      if (i) await p.waitForFunction(prev=>{
        const {ST,RUNS}=window.__ex;
        return RUNS[ST.run].frames[ST.i].s.step>prev;
      },last,{timeout:600000,polling:1000});
      const frame=await p.evaluate(()=>{
        const {ST,RUNS}=window.__ex,R=RUNS[ST.run];
        const {step,T_c,dt_s}=R.frames[ST.i].s;
        return {id:ST.run,provenance:R.source.provenance_id,step,T_c,dt_s,
                index:ST.i,count:R.frames.length,fields:R.meta.fields.length};
      });
      assert.equal(frame.id,id);
      assert.equal(frame.provenance,digest);
      assert.equal(frame.index,frame.count-1);
      assert.equal(frame.fields,133);
      const data=fs.readFileSync(path.join(root,"diagnostics.csv"),"utf8").trim().split("\n");
      const keys=data.shift().split(",");
      const row=data.map(r=>r.split(",")).find(r=>Number(r[keys.indexOf("step")])===frame.step);
      assert(row);
      for (const key of ["T_c","dt_s"]) assert.equal(frame[key],Number(row[keys.indexOf(key)]));
      assert.deepEqual(errors,[]);
      last=frame.step;
      console.log(JSON.stringify(frame));
    }
  } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
