const {chromium}=require("playwright")
const {pathToFileURL}=require("node:url")
const assert=require("node:assert/strict")
const fs=require("node:fs")
const path=require("node:path")
const folder=path.resolve(process.argv[2])
function csv(file){
    const [header,...rows]=fs.readFileSync(file,"utf8").trim().split("\n")
    const keys=header.split(",")
    return rows.map(row=>Object.fromEntries(row.split(",").map((v,i)=>[keys[i],v])))
}

async function check(browser,width){
    const page=await browser.newPage({viewport:{width,height:844},hasTouch:width<500})
    const errors=[]
    page.on("pageerror",err=>errors.push(err.message))
    await page.goto(pathToFileURL(path.join(folder,"replay.html")).href)
    await page.locator("#app").waitFor({state:"visible",timeout:12000})
    assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth))
    const plot=page.locator("#history")
    const box=await plot.boundingBox()
    for(const f of [0,0.4,1]){
        await page.mouse.move(box.x+65+f*(box.width-79),box.y+68)
        assert.equal((await plot.boundingBox()).y,box.y)
    }
    assert.equal(await page.inputValue("#time"),"48")
    await page.selectOption("#q","1")
    await page.selectOption("#extent","100")
    await page.locator("#shell").fill("100")
    assert.match(await page.textContent("#fine"),/unavailable/)
    await page.selectOption("#extent","16")
    assert.equal(await page.inputValue("#shell"),"1")
    await page.selectOption("#q","7")
    assert.equal(await page.isChecked("#log"),true)
    await page.click("#play")
    await page.waitForFunction(()=>document.getElementById("time").value!="48")
    await page.click("#play")
    const downloading=page.waitForEvent("download")
    await page.click("#export")
    const data=csv(await (await downloading).path())
    assert.equal(data.length,14400)
    let offset=0
    const reference=csv(path.join(folder,"steps.csv"))
    for(const name of ["n8","n16"]){
        const points=reference.filter(x=>x.run===name)
        assert.equal(points.length,name==="n8"?48:96)
        for(const row of points){
            const x=data[offset]
            for(const k of ["T","r","u","rho","pressure","mp","hm","h2"])
                assert.equal(+x[k],+row[k])
            assert.equal(+x.elapsed_s,+row.seconds)
            assert.equal(+x.accel,+row.net_accel)
            assert.equal(+x.press,+row.pressure_accel)
            assert.equal(+x.gravity,+row.gravity_accel)
            // The viewer uses stored tractions. The audit independently
            // recomputes them and checks both terms before subtraction.
            assert.equal(+x.viscosity,+row.traction_accel)
            assert.equal(+x.radiation,+row.radiation_accel)
            assert.equal(data[offset+99].accel,"")
            offset+=100
        }
    }
    assert.deepEqual(errors,[])
    await page.close()
}
async function main(){
    const browser=await chromium.launch({args:["--renderer-process-limit=1","--disable-gpu"]})
    try {for(const width of [390,1100])await check(browser,width)}
    finally {await browser.close()}
    console.log("Both widths, pulse playback, missing forces and 144 complete central records agree")
}
main().catch(e=>{console.error(e);process.exitCode=1})
