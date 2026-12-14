// Two managed runs with profiles. An optional HTML path tests a candidate
// page against the same server without affecting any active viewer.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {spawn} = require("node:child_process");
const {once} = require("node:events");
const {createHash} = require("node:crypto");
const fs = require("node:fs"), path = require("node:path");
const inputs = process.argv.slice(2,4), pageFile = process.argv[4];
const hashes = inputs.map(dir=>createHash("sha256")
  .update(fs.readFileSync(path.join(dir,"export","frames.f32"))).digest("hex"));

(async()=>{
  const browser = await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1"]});
  const server = spawn(path.resolve(__dirname,"../bin/titan"),["explore",...inputs],
                       {stdio:["ignore","pipe","inherit"]});
  try {
    const [line] = await once(server.stdout,"data");
    const url = line.toString().trim()+"?run=run2&compare=run1";
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    if (pageFile) await page.route(url,route=>route.fulfill({path:pageFile,contentType:"text/html"}));
    // Hold both binary responses inside the browser until another selection
    // and a live refresh have requested the same two versions.
    await page.addInitScript(()=>{
      const fetchFile = window.fetch;
      const gate = new Promise(resolve=>window.unblockProfiles=resolve);
      window.files = [];
      window.fetch = async (input,...args)=>{
        const file = new URL(input,location.href).pathname;
        if (/frames\.f32$/.test(file)) {
          window.files.push(file);
          await gate;
        }
        return fetchFile(input,...args);
      };
    });
    await page.goto(url);
    await page.waitForFunction(()=>window.files.length>=2,null,{timeout:10000});
    await page.evaluate(()=>{
      window.repeats = Promise.all([window.__ex.selectRun(),window.__ex.refresh()]);
    });
    await page.waitForFunction(()=>performance.getEntriesByType("resource")
      .filter(r=>r.name.includes("runs.json")).length>=2);
    await page.evaluate(()=>window.unblockProfiles());
    await page.waitForFunction(()=>window.__ready);
    const result = await page.evaluate(async()=>{
      await window.repeats;
      const {RUNS,ST} = window.__ex;
      const hashes = [];
      for (const name of ["run1","run2"]) {
        const r = RUNS[name];
        if (!r?.buf || r.err) throw Error(r?.err || "Missing "+name);
        const bytes = new Uint8Array(await crypto.subtle.digest("SHA-256",r.buf));
        hashes.push(Array.from(bytes,b=>b.toString(16).padStart(2,"0")).join(""));
      }
      return {hashes,files:window.files,active:ST.run};
    });
    assert.equal(result.active,"run2");
    assert.deepEqual(result.hashes,hashes);
    assert.deepEqual(result.files.map(f=>f.split("/").at(-2)),["run2","run1"]);
    assert.deepEqual(errors,[]);
    console.log(JSON.stringify(result));
  } finally {
    server.kill();
    await browser.close();
  }
})().catch(e=>{console.error(e);process.exitCode=1});
