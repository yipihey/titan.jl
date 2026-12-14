// Compare two explorer pages against the same immutable run on loopback.
// Pass a URL with ?run=..., then two HTML paths and an optional pair count.
const {chromium}=require("playwright");
const {readFileSync}=require("node:fs");
const assert=require("node:assert/strict");
const [url,a,b,n=3]=process.argv.slice(2);
const target=new URL(url);
assert.equal(target.hostname,"127.0.0.1");
const versions=[a,b].map(file=>readFileSync(file,"utf8"));
(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    let reference;
    for(let pair=0;pair<+n;pair++) for (const version of pair%2?[1,0]:[0,1]) {
      const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
      const errors=[];
      page.on("pageerror",e=>errors.push(String(e)));
      await page.route(url,route=>route.fulfill({contentType:"text/html; charset=utf-8",body:versions[version]}));
      await page.goto(url);
      await page.waitForFunction(()=>window.__ready);
      const result=await page.evaluate(async()=>{
        const end=performance.now();
        const files=performance.getEntriesByType("resource").filter(e=>/\/(frames\.(json|f32)|perf\.csv)$/.test(new URL(e.name).pathname));
        if (!files.some(e=>e.name.includes("frames.f32"))) throw Error("missing profile");
        const {RUNS,ST}=window.__ex,r=RUNS[ST.run];
        if (!r?.frames?.length || r.err) throw Error("load failed");
        const profiles=Object.keys(r.frames[0].f),history=Object.keys(r.frames[0].s);
        const raw=new Float64Array(r.frames.reduce((len,fr)=>len+profiles.length*fr.n+history.length,0));
        let offset=0;
        for (const {f,s,n} of r.frames) {
          for(const k of profiles) {
            if (f[k]?.length!==n) throw Error("wrong field length "+k);
            raw.set(f[k],offset);
            offset+=n;
          }
          for(const k of history) raw[offset++]=s[k];
        }
        // Canonicalize NaNs. Scientific gaps may have different NaN payloads.
        for(let i=0;i<offset;i++) if (Number.isNaN(raw[i])) raw[i]=NaN;
        const digest=async data=>Array.from(new Uint8Array(await crypto.subtle.digest("SHA-256",data)),v=>v.toString(16).padStart(2,"0")).join("");
        const encode=value=>digest(new TextEncoder().encode(JSON.stringify(value)));
        const schema=await encode([profiles,history,r.frames.map(f=>f.n)]);
        if (!Object.keys(r.ranges).length) throw Error("missing axis limits");
        return {ms:Math.round(end-Math.max(...files.map(e=>e.responseEnd))),run:ST.run,frames:r.frames.length,
          fields:profiles.length,scalars:history.length,values:offset,schema,hash:await digest(raw),axes:await encode(r.ranges)};
      });
      assert.deepEqual(errors,[]);
      assert.equal(result.run,target.searchParams.get("run"));
      const {ms,...science}=result;
      reference??=science;
      assert.deepEqual(science,reference);
      console.log(JSON.stringify({pair,version,...result}));
      await page.close();
    }
  } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1})
