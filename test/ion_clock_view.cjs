// Check a real viewer via its mounted base URL, including binary updates.
const {chromium}=require("playwright")
const assert=require("node:assert/strict")
const fs=require("node:fs")

async function run(browser,width,mesh){
 const page=await browser.newPage({viewport:{width,height:850},hasTouch:width<500})
 const errors=[]
 page.on("pageerror",e=>errors.push(e.message))
 const count=mesh?4:3
 await page.goto(new URL(mesh?"mesh.html":"clock.html",process.argv[2]).href)
 await page.waitForFunction(()=>document.getElementById("status").textContent.startsWith("Verified"))
 await page.waitForFunction(()=>!busy)
 assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth),width)
 const stat=await page.evaluate(()=>series.map(s=>[s.frames.length,s.frames.at(-1).time,s.frames[0].zones[20].T]))
 assert.equal(stat.length,count)
 if(mesh){
   assert.deepEqual(await page.evaluate(()=>series.map(s=>s.frames[0].zones.length)),[100,115,115,145])
   assert(await page.evaluate(()=>series.every(s=>{
     const zones=s.frames[0].zones
     for(let i=0;i<145;i++){
       const k=probe(s,i),mass=midpoint(series[3],i)
       if(!(zones[k].mass>=mass&&(zones[k-1]?.mass??0)<mass))return false
     }
     return true
   })))
 }
 assert(stat.every(([count,t,T])=>count>1&&t>0&&T>0))
 assert.equal(await page.evaluate(()=>selection),Math.min(...stat.map(r=>r[1])))
 for(const id of ["profile","history","tracking"]){
   const canvas=page.locator("#"+id)
   const before=await canvas.boundingBox()
   const x=before.x+before.width*.6,y=before.y+before.height/2
   await page.mouse.move(x,y)
   await page.mouse.move(x+1,y)
   assert.deepEqual(await canvas.boundingBox(),before)
 }
 await page.selectOption("#quantity","14")
 await page.selectOption("#axis","mass")
 await page.selectOption("#diagnostic","1")
 await page.evaluate(()=>{$("shell").value=mesh?52:21;$("shell").dispatchEvent(new Event("input"));jump(0)})
 assert.equal(await page.evaluate(()=>Array.from($("readout").rows).filter(r=>r.cells[1].textContent==="—").length),count-1)
 await page.click("#play")
 await page.waitForFunction(()=>+$("clock").value>1)
 await page.click("#play")
 await page.check("#follow")
 const metrics=await page.evaluate(()=>series.map(s=>{
   const k=probe(s,+$("shell").value-1)
   const h=snapshot(s),row=h.zones[k]
   const sum=s.frames.slice(0,h.step).reduce((a,f)=>a+f.zones[k].viscosity,0)
   return [row.viscositySum===sum,$("readout").rows[series.indexOf(s)].cells[4].textContent===fmt(sum)]
 }))
 assert(metrics.flat().every(Boolean))
 for(const id of ["export","snapshot"]){
   const [download]=await Promise.all([page.waitForEvent("download"),page.click("#"+id)])
   const [header,...rows]=fs.readFileSync(await download.path(),"utf8").trim().split("\n")
   const keys=header.split(",")
   assert.equal(rows.length,id==="snapshot"?(mesh?475:300):stat.reduce((n,r)=>n+r[0],0))
   if(id==="export"){
     const first=rows[0].split(",")
     assert.equal(+first[keys.indexOf("T")],stat[0][2])
     assert.equal(+first[keys.indexOf("k")],21)
     if(mesh){
       const last=rows.at(-1).split(",")
       assert.equal(+last[keys.indexOf("k")],52)
       assert.equal(first[keys.indexOf("probe_g")],last[keys.indexOf("probe_g")])
       assert.equal(new Set(rows.map(r=>r.split(",")[keys.indexOf("contract")])).size,4)
     }
   }
 }
 const offsets=[]
 page.on("response",r=>{if(r.url().endsWith(".bin"))offsets.push(+r.headers()["x-titan-offset"])})
 await page.evaluate(async()=>{await refresh()})
 assert.equal(offsets.length,count)
 assert(offsets.every(x=>x>0))
 assert.deepEqual(errors,[])
 await page.close()
 console.log(width,stat.map(r=>r[0]),"frames, linked shell, playback, exports and refresh passed")
}
;(async()=>{
 const browser=await chromium.launch({args:["--renderer-process-limit=1","--disable-gpu"]})
 try{for(const width of [390,1100])await run(browser,width,process.argv[3]==="mesh")}
 finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1})
