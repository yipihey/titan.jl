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
    function publish(count,bytes) {
      const index = JSON.stringify({...meta,frames:meta.frames.slice(0,count)});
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
    await page.goto(line.toString().trim());
    await page.waitForFunction(()=>window.__ready);
    await verify(n-1,prefix,0);
    const refresh=()=>page.evaluate(()=>window.__ex.refresh());
    await refresh();
    assert.equal(downloads.length,0);
    publish(n,raw);
    await refresh();
    await verify(n,raw,prefix.length);
    // A same-size replacement with one changed bit must invalidate the prefix.
    const changed=Buffer.from(raw);
    changed[0]^=1;
    publish(n,changed);
    await refresh();
    await verify(n,changed,0);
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
