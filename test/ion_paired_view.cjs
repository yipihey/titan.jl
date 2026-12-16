const {chromium}=require("playwright")
const assert=require("node:assert/strict")
const fs=require("node:fs")
const path=require("node:path")
const {pathToFileURL}=require("node:url")
const dir=path.resolve(process.argv[2])
const raw=fs.readFileSync(path.join(dir,"steps.csv"),"utf8")
const [header,...body]=raw.trim().split("\n")
const keys=header.split(",")
const rows=body.map(line=>Object.fromEntries(line.split(",").map((v,j)=>[keys[j],Number(v)])))
const budget=fs.readFileSync(path.join(dir,"budget.csv"),"utf8")

async function check(browser,width){
  const page=await browser.newPage({viewport:{width,height:844},hasTouch:width<500})
  const errors=[]
  page.on("pageerror",e=>errors.push(e.message))
  await page.goto(process.argv[3]||pathToFileURL(path.join(dir,"replay.html")).href)
  assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth),width)
  const canvas=page.locator("#plot")
  const rect=await canvas.boundingBox()
  const balances=await page.evaluate(()=>{
    const result={}
    const face=document.querySelector("#face"),time=document.querySelector("#time")
    for(const j of [7,8,19,20]){
      face.value=j
      for(let step=261;step<=303;step++){
        time.value=step
        time.dispatchEvent(new Event("input"))
        result[[j,step]]=[...document.querySelectorAll("#budget tr")].map(r=>[...r.cells].slice(1).map(c=>c.textContent))
      }
    }
    return result
  })
  for(const line of budget.trim().split("\n").slice(1)){
    const [parts,step,j,mass,...values]=line.split(",").map(Number)
    const table=balances[[j,step]]
    values.forEach((x,i)=>assert.equal(table[i][Math.log2(parts)],String(Number((x*.01).toPrecision(i===6?2:5)))))
    if(step>278)assert.ok(table.every(r=>r[2]==="—"))
  }
  const displays=await page.evaluate(()=>{
    const results=[]
    for(const q of [...document.querySelectorAll("#quantity option")]){
      document.querySelector("#quantity").value=q.value
      document.querySelector("#quantity").dispatchEvent(new Event("change"))
      for(let i=261;i<=303;i++){
        const t=document.querySelector("#time")
        t.value=i
        t.dispatchEvent(new Event("input"))
        results.push([q.value,i,[...document.querySelectorAll("#values tr")]
          .map(row=>[...row.cells].map(x=>x.textContent))])
      }
    }
    return results
  })
  for(const [name,n,table] of displays){
    const factor=({mass_velocity:.01,mass_radius:1e-5})[name]||1
    assert.equal(table.length,["mass_velocity","mass_radius"].includes(name)?6:5)
    for(const [tag,parts,shown] of table){
      const start=tag.slice(2),archive=start==="Archive"
      const row=rows.find(x=>x.n+1===n&&x.i===x.N&&(archive||x.start===+start&&x.parts===+parts))
      const key=archive?(name==="mass_radius"?"original_r":"original_u"):name
      assert.equal(shown,row?String(Number((row[key]*factor).toPrecision(6))):"—")
    }
  }
  await page.selectOption("#quantity","mass_velocity")
  for(const f of [.2,.8,1]){
    await page.mouse.move(rect.x+68+(rect.width-82)*f,rect.y+50)
    assert.equal((await canvas.boundingBox()).y,rect.y)
  }
  assert.equal(await page.inputValue("#time"),"303")
  await page.selectOption("#origin","260")
  assert.equal(await page.locator("#values tr").count(),4)
  await page.selectOption("#origin","254")
  assert.equal(await page.locator("#values tr").count(),3)
  await page.selectOption("#origin","")
  await page.selectOption("#window","278")
  assert.equal(await page.inputValue("#time"),"278")
  await page.click("#play")
  await page.waitForFunction(()=>document.querySelector("#time").value!=="278")
  await page.click("#play")
  await page.selectOption("#window","254")
  await page.locator("#time").fill("255")
  assert.equal(await page.locator("#values td:last-child").first().textContent(),"—")
  const download=page.waitForEvent("download")
  await page.click("#download")
  assert.equal(fs.readFileSync(await (await download).path(),"utf8"),raw)
  const second=page.waitForEvent("download")
  await page.click("#forces")
  assert.equal(fs.readFileSync(await (await second).path(),"utf8"),budget)
  assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth),width)
  assert.deepEqual(errors,[])
  await page.close()
}
async function main(){
  const browser=await chromium.launch({args:["--renderer-process-limit=1","--disable-gpu"]})
  try {for(const width of [390,1100])await check(browser,width)}
  finally {await browser.close()}
  console.log("Both widths, all clock comparisons, playback, time windows and raw CSV match")
}
main().catch(e=>{console.error(e);process.exitCode=1})
