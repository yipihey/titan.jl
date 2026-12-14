// Mobile loads. Arguments are optional --reopen, URLs with ?run=..., then the binary reference.
const {chromium}=require("playwright");
const {readFileSync}=require("node:fs");
const {createHash}=require("node:crypto");
const assert=require("node:assert/strict");
const urls=process.argv.slice(2), file=urls.pop();
const reopen=urls[0]==="--reopen";
if (reopen) urls.shift();
const expected=createHash("sha256").update(readFileSync(file)).digest("hex");
(async()=>{
 const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1"]});
 try {
  for (const url of urls) {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(String(e)));
    const cdp=await page.context().newCDPSession(page);
    await cdp.send("Network.enable");
    await cdp.send("Network.emulateNetworkConditions",{offline:false,latency:50,downloadThroughput:1250000,uploadThroughput:1250000});
    const profiles=new Set(), status=new Map();
    cdp.on("Network.requestWillBeSent",e=>{
      if (new URL(e.request.url).pathname.endsWith("/frames.f32")) profiles.add(e.requestId);
    });
    cdp.on("Network.responseReceivedExtraInfo",e=>status.set(e.requestId,e.statusCode));
    for (let i=0;i<(reopen?2:1);i++) {
      if (i) await page.goto("about:blank");
      await page.goto(url);
      await page.waitForFunction(()=>window.__ready,undefined,{timeout:90000});
      const result=await page.evaluate(async()=>{
        const ms=Math.round(performance.now()), {RUNS,ST}=window.__ex, r=RUNS[ST.run];
        if(!r?.buf||r.err) throw Error("Failed to load "+r?.err);
        const files=[...performance.getEntriesByType("navigation"),...performance.getEntriesByType("resource")]
          .filter(e=>e.initiatorType!=="other")
          .map(e=>[new URL(e.name).pathname.split("/").pop(),e.encodedBodySize,Math.round(e.responseEnd)]);
        const hash=Array.from(new Uint8Array(await crypto.subtle.digest("SHA-256",r.buf)),b=>b.toString(16).padStart(2,"0")).join("");
        return {ms,run:ST.run,n:r.frames.length,bytes:files.reduce((a,e)=>a+e[1],0),files,hash};
      });
      assert.equal(result.run,new URL(url).searchParams.get("run"));
      assert.equal(result.hash,expected);
      assert.deepEqual(errors,[]);
      if (reopen) {
        const codes=[...profiles].map(id=>status.get(id));
        result.profileStatus=codes.at(-1);
        assert.deepEqual(codes,i?[200,304]:[200]);
        // Resource Timing reports the cached representation size for a 304.
        if (result.profileStatus===304) {
          const profile=result.files.find(row=>row[0]==="frames.f32");
          result.bytes-=profile[1];
          profile[1]=0;
        }
      }
      console.log(JSON.stringify(result));
    }
    await page.close();
  }
 }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1})
