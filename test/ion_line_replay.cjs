const {chromium}=require("playwright")
const {pathToFileURL}=require("node:url")
const assert=require("node:assert/strict")
const fs=require("node:fs")
const path=require("node:path")

async function verify(browser,width) {
    const page=await browser.newPage({viewport:{width,height:844},hasTouch:width<500})
    const errors=[]
    page.on("pageerror",e=>errors.push(e.message))
    await page.goto(pathToFileURL(path.resolve(process.argv[2],"replay.html")).href)
    assert.equal(await page.evaluate(()=>frames.length),42)
    assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth))
    const chart=page.locator("#plot")
    const box=await chart.boundingBox()
    for(const i of [1,0.5,0]){
        await page.mouse.move(box.x+70+i*(box.width-86),box.y+100)
        assert.equal((await chart.boundingBox()).y,box.y)
    }
    assert.equal(await page.inputValue("#shell"),"1")
    await page.selectOption("#start","292")
    await page.selectOption("#policy","0.000001")
    await page.selectOption("#parts","2")
    await page.selectOption("#time","1")
    await page.selectOption("#quantity","10")
    const request=page.waitForEvent("download")
    await page.click("#csv")
    const file=await (await request).path()
    const rows=fs.readFileSync(file,"utf8").trim().split("\n").slice(1).map(s=>s.split(",").map(Number))
    assert.equal(rows.length,100)
    const f=await page.evaluate(()=>active())
    assert.deepEqual(rows,f.data.map(a=>[292,2,1,f.seconds,1e-6,...a]))
    assert.equal(rows.reduce((a,b)=>a[7]>b[7]?a:b)[5],53)
    assert.deepEqual(errors,[])
    await page.close()
}

async function main(){
    const browser=await chromium.launch({args:["--renderer-process-limit=1","--disable-gpu"]})
    try { for(const width of [390,1100])await verify(browser,width) }
    finally { await browser.close() }
    console.log("Line profiles, probe stability and full precision CSV verified at 390 and 1100 px")
}
main().catch(e=>{console.error(e);process.exitCode=1})
