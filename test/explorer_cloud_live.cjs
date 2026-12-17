// node test/explorer_cloud_live.cjs URL_WITH_RUN MANAGED_RUN [--snapshot]
// Keep the mobile viewer at its latest frame through two actual updates.
const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const fs=require("node:fs");
const path=require("node:path");
const [url,root]=process.argv.slice(2);
const id=new URL(url).searchParams.get("run");
const hash=data=>require("node:crypto").createHash("sha256").update(data).digest("hex");
const digest=hash(fs.readFileSync(path.join(root,"provenance.json")));

(async()=>{
  const browser=await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1",
    "--js-flags=--single-threaded","--disable-background-networking"]});
  try {
    const p=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    p.on("pageerror",e=>errors.push(String(e)));
    const profiles=new Map(), histories=new Map();
    p.on("response",response=>{
      const file=new URL(response.url());
      if (response.ok() && file.pathname.endsWith("/"+id+"/frames.f32"))
        profiles.set(file.searchParams.get("v"),response.headers());
      if (response.ok() && response.headers()["x-titan-layout"]==="text-v1" &&
          file.pathname.includes("/"+id+"/"))
        histories.set(file.searchParams.get("v")+"/"+file.pathname.split("/").pop(),response);
    });
    await p.goto(url);
    await p.waitForFunction(()=>window.__ready);
    let last=-1, previousBytes=0;
    const samples=process.argv[4]==="--snapshot" ? 1 : 3;
    for (let i=0;i<samples;i++) {
      if (i) await p.waitForFunction(prev=>{
        const {ST,RUNS}=window.__ex;
        return RUNS[ST.run].frames[ST.i].s.step>prev;
      },last,{timeout:600000,polling:1000});
      const frame=await p.evaluate(async()=>{
        const {ST,RUNS}=window.__ex,R=RUNS[ST.run];
        const {step,T_c,dt_s}=R.frames[ST.i].s;
        const digest=await crypto.subtle.digest("SHA-256",R.buf);
        return {id:ST.run,provenance:R.source.provenance_id,step,T_c,dt_s,
                version:R.v,bytes:R.buf.byteLength,
                sha256:Array.from(new Uint8Array(digest),b=>b.toString(16).padStart(2,"0")).join(""),
                index:ST.i,count:R.frames.length,fields:R.meta.fields.length};
      });
      assert.equal(frame.id,id);
      assert.equal(frame.provenance,digest);
      assert.equal(frame.index,frame.count-1);
      assert.equal(frame.fields,133);
      const energy=p.locator("#sec_mg .prof").filter({hasText:"Radiation energy density E_g"});
      assert.match(await energy.textContent(),/faint Lyman–Werner profile/);
      assert.match(await p.evaluate(()=>window.__ex.RUNS[window.__ex.ST.run].desc.lw_fraction_per_step),
                   /heating nor solver error/);
      // The writer may have advanced again. Only the observed prefix is fixed.
      const bytes=fs.readFileSync(path.join(root,"export","frames.f32")).subarray(0,frame.bytes);
      assert.equal(bytes.length,frame.bytes);
      assert.equal(hash(bytes),frame.sha256);
      const headers=profiles.get(frame.version);
      // A new segment starts with one checkpoint. The server enables
      // delta coding only after observing two equal-size frames.
      frame.layout=headers["x-titan-layout"];
      assert.equal(frame.layout,frame.count===1 ? "byteplanes-v1" : "frame-delta-v1");
      if (frame.count===1) assert.equal(headers["x-titan-stride"],undefined);
      else assert.equal(+headers["x-titan-stride"],frame.bytes/frame.count);
      assert.equal(headers["content-encoding"],"gzip");
      frame.reused=Number(headers["x-titan-offset"]);
      frame.transferred=Number(headers["content-length"]);
      assert.equal(frame.reused,previousBytes);
      assert(frame.transferred>0);
      previousBytes=frame.bytes;
      for (const key of ["frames.json","perf.csv"]) {
        const response=histories.get(frame.version+"/"+key);
        if (!response) continue;
        const h=response.headers();
        // An independent whole-file request measures the baseline at the
        // very same version. It is not part of the viewer's normal traffic.
        const full=await p.request.get(response.url(),{headers:{"Accept-Encoding":"gzip"}});
        assert.equal(full.status(),200);
        const bytes=await full.body();
        const retained=await p.evaluate(async key=>{
          const {ST,RUNS}=window.__ex, a=RUNS[ST.run].textBytes[key];
          const digest=await crypto.subtle.digest("SHA-256",a);
          return Array.from(new Uint8Array(digest),b=>b.toString(16).padStart(2,"0")).join("");
        },key);
        assert.equal(retained,hash(key==="frames.json" ? bytes.subarray(0,-2) : bytes));
        const reused=Number(h["x-titan-offset"]);
        assert.equal(reused+(await response.body()).length,bytes.length);
        frame[key]={reused,transferred:Number(h["content-length"]),full:Number(full.headers()["content-length"])};
        await full.dispose();
      }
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
