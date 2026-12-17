// node test/explorer_crossings.cjs EXPLORER_BASE_URL [REFERENCE OVERLAY]
const assert = require("node:assert/strict");
const {readFileSync} = require("node:fs");
const {chromium} = require("playwright");

(async()=>{
  const [url,ref="run74",other="run75"] = process.argv.slice(2);
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    await page.goto(url+"?run="+ref+"&compare="+other+"&density=1e-14");
    await page.waitForFunction(()=>window.__ready && document.querySelectorAll("#crossRows tr").length===2)
      .catch(async e=>{
        console.error(await page.locator("#key").innerText());
        throw Error(errors.join("\n")||e.message);
      });
    const text = ()=>page.locator("#crossRows").innerText();
    console.log(await text());
    assert.match(await text(),/103 → 104/);
    assert.match(await text(),/162 → 163/);
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=window.innerWidth));
    const wait = page.waitForEvent("download",{timeout:5000});
    await page.click("#crossCSV");
    const rows = readFileSync(await (await wait).path(),"utf8").trim().split("\r\n").slice(1)
      .map(r=>r.replaceAll('"',"").split(","));
    assert.deepEqual(rows.map(r=>r[0]),[ref,ref,other,other]);
    assert.deepEqual(rows.map(r=>+r[4]),[103,104,162,163]);
    const delta = (a,b)=>(+a[5]-b[5])+(+a[6]-b[6]);
    for (const [i,r] of rows.entries()) {
      assert(r[1] && r[2]);
      assert.equal(+r[3],1e-14);
      assert.equal(+r[7]<1e-14,i%2===0);
      assert(+r[8]>0 && +r[9]>0);
      if (i>=2) {
        assert.equal(+r[10],delta(rows[2],rows[1]));
        assert.equal(+r[11],delta(rows[3],rows[0]));
      }
    }
    for (const [value,message] of [["1e-48",/Starts at/],["1",/Below target/],["0",/positive density/]]) {
      await page.fill("#crossRho",value);
      assert.match(await text(),message);
      assert(await page.isDisabled("#crossCSV"));
    }
    await page.fill("#crossRho","1e-14");
    await page.evaluate(k=>{
      window.__ex.RUNS[k].frames.splice(1,1);
      window.__ex.drawAll();
    },other);
    assert.match(await text(),/Gap/);
    await page.selectOption("#mtch","time_s");
    assert(await page.isHidden("#densityCrossings"));
    assert.deepEqual(errors,[]);
  } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
