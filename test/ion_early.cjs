// Test the generated offline replay and its full-precision export.
const { chromium } = require("playwright")
const { pathToFileURL } = require("node:url")
const path = require("node:path")
const fs = require("node:fs")
const assert = require("node:assert/strict")
const root = path.resolve(process.argv[2])

async function test(browser, width) {
    const page = await browser.newPage({viewport:{width,height:844},hasTouch:width<500})
    const errors=[]
    page.on("pageerror", e=>errors.push(e.message))
    await page.goto(pathToFileURL(path.join(root,"motion.html")).href)
    assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=window.innerWidth))
    const step=page.locator("#step")
    await page.selectOption("#mode",{index:2})
    const saved=page.waitForEvent("download")
    await page.click("#csv")
    const lines=fs.readFileSync(await (await saved).path(),"utf8").trim().split("\n")
    assert.equal(lines.length,26)
    const points=lines.slice(1).map(line=>line.split(",").map(Number))
    const [header,...history]=fs.readFileSync(path.join(root,"history.csv"),"utf8").trim().split("\n")
    const keys=header.split(",")
    let checked=0
    for(const line of history) {
        const values=line.split(",")
        const get=k=>values[keys.indexOf(k)]
        if(!get("ref_u")||Number(get("step"))<279)continue
        const point=points[Number(get("step"))-279]
        const index=lines[0].split(",").indexOf(get("start")+"_"+get("N")+"_m_s")
        assert.ok(index>=3)
        assert.equal(point[0],Number(get("step")))
        assert.ok(Math.abs(point[1]-Number(get("elapsed")))<1e-8)
        assert.equal(point[2],Number(get("ref_u"))/100)
        assert.equal(point[index],Number(get("u"))/100)
        checked++
    }
    assert.equal(checked,125)
    const before=await page.locator("#plot").boundingBox()
    for(const [i,point] of points.entries()) {
        await step.fill(String(i+279))
        const table=await page.locator("#values tr td:last-child").allTextContents()
        assert.deepEqual(table,point.slice(2).map(v=>v.toFixed(3)))
    }
    assert.deepEqual(await page.locator("#plot").boundingBox(),before)
    await page.click("#play")
    await page.waitForFunction(()=>Number(document.getElementById("step").value)>279 &&
                                  Number(document.getElementById("step").value)<303)
    await page.click("#play")
    assert.equal(await page.locator("#play").textContent(),"Play")
    await page.selectOption("#mode",{index:1})
    assert.equal(await page.locator("#values tr").count(),3)
    const plot=page.locator("#plot")
    if(width<500)await plot.tap({position:{x:47,y:120}})
    else await plot.hover({position:{x:47,y:120}})
    assert.equal(await step.inputValue(),"279")
    assert.deepEqual(errors,[])
    await page.close()
}

async function main() {
    const browser=await chromium.launch({headless:true,args:["--renderer-process-limit=1","--disable-gpu"]})
    try { for(const width of [390,1100])await test(browser,width) }
    finally { await browser.close() }
    console.log("Verified motion replay and export at mobile and desktop widths")
}
main().catch(e=>{console.error(e);process.exitCode=1})
