// Replay an append and restart in a private scratch export. Pass a real export directory.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {createHash} = require("node:crypto");
const {spawn} = require("node:child_process");
const {once} = require("node:events");
const fs = require("node:fs"), os = require("node:os"), path = require("node:path");
const source = process.argv[2];
const read = file => fs.readFileSync(path.join(source,file));
const meta = JSON.parse(read("frames.json")), raw = read("frames.f32");
const n = meta.frames.length;
assert(n>3);
const size = count => count===n ? raw.length : meta.frames[count].off;
const hash = bytes => createHash("sha256").update(bytes).digest("hex");

(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1"]});
  const scratch = fs.mkdtempSync(path.join(os.tmpdir(),"titan-refresh-"));
  let server;
  try {
    function publish(count,bytes,frames=meta.frames.slice(0,count)) {
      const index = JSON.stringify({...meta,frames});
      for (const [file,data] of [["frames.f32",bytes],["frames.json",index]]) {
        const target = path.join(scratch,file);
        fs.writeFileSync(target+".tmp",data);
        fs.renameSync(target+".tmp",target);
      }
    }
    const prefix = raw.subarray(0,size(n-1));
    publish(n-1,prefix);
    server = spawn(path.resolve(__dirname,"../bin/titan"),["explore",scratch],{stdio:["ignore","pipe","inherit"]});
    const [line] = await once(server.stdout,"data");
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[], downloads=[];
    page.on("pageerror",e=>errors.push(String(e)));
    page.on("response",r=>{
      if (new URL(r.url()).pathname.endsWith("frames.f32")) downloads.push(r.headers());
    });
    async function verify(count,bytes,start) {
      const result=await page.evaluate(async()=>{
        const {ST,RUNS}=window.__ex, R=RUNS[ST.run];
        if (R.err) throw Error(R.err);
        const digest=await crypto.subtle.digest("SHA-256",R.buf);
        return [R.frames.length,ST.i,Array.from(new Uint8Array(digest),x=>x.toString(16).padStart(2,"0")).join("")];
      });
      assert.deepEqual(result,[count,count-1,hash(bytes)]);
      assert.equal(downloads.length,1);
      const headers=downloads.pop();
      assert.equal(headers["x-titan-layout"],"byteplanes-v1");
      assert.equal(+headers["x-titan-offset"],start);
      console.log(count,"frames",start,"reused bytes",headers["content-length"],"transferred bytes");
    }
    const url=line.toString().trim();
    // Compare every profile (including derived ones), scalar, label and
    // availability flag against an independent full load of the same files.
    const fingerprint = p=>p.evaluate(async()=>{
      const {ST,RUNS}=window.__ex, r=RUNS[ST.run];
      if (r.err) throw Error(r.err);
      const names=Object.keys(r.frames[0].f).sort();
      const scalars=Object.keys(r.frames[0].s).sort();
      const count=r.frames.reduce((sum,{n})=>sum+n*names.length+scalars.length,0);
      const numbers=new Float64Array(count);
      let j=0;
      for (const {f,s} of r.frames) {
        for (const key of names) {numbers.set(f[key],j);j+=f[key].length}
        for (const key of scalars) numbers[j++]=s[key];
      }
      if (j!==count) throw Error("Profile shape changed");
      const digest=await crypto.subtle.digest("SHA-256",numbers);
      return [names,scalars,r.desc,r.scalars,[...r.fin],Array.from(new Uint8Array(digest))];
    });
    async function compareCold() {
      const fresh=await browser.newPage();
      try {
        await fresh.goto(url);
        await fresh.waitForFunction(()=>window.__ready);
        const a=await fingerprint(page), b=await fingerprint(fresh);
        assert.deepEqual(a,b);
      } finally {await fresh.close()}
    }
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    await verify(n-1,prefix,0);
    const refresh=()=>page.evaluate(()=>window.__ex.refresh());
    await refresh();
    assert.equal(downloads.length,0);
    publish(n,raw);
    const ms=await page.evaluate(async()=>{
      const {ST,RUNS,refresh}=window.__ex, old=RUNS[ST.run];
      const t=performance.now();
      await refresh();
      const elapsed=Math.round(performance.now()-t), updated=RUNS[ST.run];
      if (updated.frames[1].f.zone!==old.frames[1].f.zone) throw Error("Recomputed unchanged frame");
      for (const {f} of updated.frames) {
        if (f.logr.buffer!==updated.buf || Object.values(f).some(a=>a.buffer===old.buf))
          throw Error("Retained an obsolete profile buffer");
      }
      return elapsed;
    });
    console.log("append to redraw",ms,"ms");
    await verify(n,raw,prefix.length);
    await compareCold();
    // Same profile bytes, revised scalar history. The changed step and
    // its successors must be recalculated, including neighbouring differences.
    const revised=structuredClone(meta.frames);
    const dt=meta.scalars.indexOf("dt_s");
    assert(dt>=0 && revised[n-2].s[dt]>0);
    revised[n-2].s[dt]*=2;
    publish(n,raw,revised);
    await page.evaluate(async()=>{
      const {ST,RUNS,refresh}=window.__ex, old=RUNS[ST.run];
      await refresh();
      const updated=RUNS[ST.run];
      for (const i of [-2,-1]) if (updated.frames.at(i).f.zone===old.frames.at(i).f.zone)
        throw Error("Retained stale diagnostics after scalar correction");
    });
    await verify(n,raw,raw.length);
    await compareCold();
    // A same-size replacement with one changed bit must invalidate the prefix.
    const changed=Buffer.from(raw);
    changed[0]^=1;
    publish(n,changed);
    await refresh();
    await verify(n,changed,0);
    await compareCold();
    publish(n-1,prefix);
    await refresh();
    await verify(n-1,prefix,0);
    assert.deepEqual(errors,[]);
  } finally {
    if (server?.exitCode===null) server.kill();
    await browser.close();
    fs.rmSync(scratch,{recursive:true,force:true});
  }
})().catch(e=>{console.error(e);process.exitCode=1});
