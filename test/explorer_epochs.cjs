// node test/explorer_epochs.cjs URL_WITH_Z19_RUN RED_RUN_ID
const assert = require("node:assert/strict");
const {chromium} = require("playwright");

(async()=>{
  const [url,other] = process.argv.slice(2);
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    await page.goto(url);
    await page.waitForFunction(()=>window.__ready);
    const chips = await page.textContent("#chips");
    assert(chips.includes("log₁₀(ρ_c/m_H) in cm⁻³"));
    assert(chips.includes("Protostar criterion"));
    assert.match(await page.textContent("#origin"),/gas at z = 19/);
    assert.equal(await page.textContent("#warning"),"");
    await page.selectOption("#ovr",other);
    await page.waitForFunction(()=>document.querySelector("#warning").textContent.includes("9 Myr apart"));
    await page.selectOption("#ovr","none");
    await page.waitForFunction(()=>!document.querySelector("#warning").textContent);
    assert.deepEqual(errors,[]);
    console.log("Epoch labels and mixed comparison warning passed");
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
