// Compare the displayed arrival times with the independent mass aggregation.
const {chromium}=require("playwright")
const assert=require("node:assert/strict")
const fs=require("node:fs")
function parse(csv){
 const [header,...rows]=csv.trim().split("\n")
 const keys=header.split(",")
 return rows.map(row=>{
   const values=row.split(",")
   assert.equal(keys.length,values.length)
   return Object.fromEntries(keys.map((k,i)=>[k,values[i]]))
 })
}
function close(a,b,scale=1){
 assert(Math.abs(a-b)<=128*Number.EPSILON*Math.max(Math.abs(a),Math.abs(b),scale),[a,b])
}
function checkDisplay(text,value){
 // The compact table shows two significant digits in scientific notation
 // and three in fixed notation. The downloaded data keep both clock words.
 const digits=Math.abs(value)>=1e4||Math.abs(value)<.01?2:3
 assert.equal(+text,+value.toPrecision(digits))
}
const expected=parse(fs.readFileSync(process.argv[3],"utf8"))
const children=process.argv[4]?parse(fs.readFileSync(process.argv[4],"utf8")):null
const work=process.argv[5]?parse(fs.readFileSync(process.argv[5],"utf8")):null
const energyHistory=process.argv[6]?parse(fs.readFileSync(process.argv[6],"utf8")):null
const labels={base:"1×",flat:"2× flat",t2:"2× T"}
async function checkChildren(page){
 await page.selectOption("#parentPick","22")
 assert.equal(await page.inputValue("#shell"),"55")
 await page.click("#pairEnd")
 assert.equal(await page.isChecked("#follow"),false)
 const show=await page.textContent("#cellNote")
 assert(show.includes("5.363 percentage points"),show)
 const [download]=await Promise.all([page.waitForEvent("download"),page.click("#exportCells")])
 const rows=parse(fs.readFileSync(await download.path(),"utf8"))
 const samples=await page.evaluate(()=>Array.from({length:15},(_,j)=>{
   const pairs=series.slice(1,3).map(s=>members(s,snapshot(s),j+11))
   return {cells:pairs.flat(),split:molecularSplit(...pairs)}
 }))
 for(const r of children){
   const point=samples[+r.parent-11].cells.find((c,i)=>c.k===+r.k&&(r.case==="flat"?i<2:i>=2))
   close(point.weight,+r.weight)
   close(point.z.h2,+r.h2)
   close(point.z.viscositySum,+r.viscosity)
   close(point.z.compressionSum,+r.compression)
   if(r.parent!=="22")continue
   const c=rows.find(s=>s.grid===labels[r.case]&&s.k===r.k)
   assert(c&&c.time_lo_s==="0"&&c.parent==="22"&&c.contract.length===64)
   assert.equal(+c.time_s,+r.time)
   close(+c.mass_share,+r.weight)
   close(+c.T_K,+r.T)
   close(+c.h2_H_fraction,+r.h2)
   close(+c.viscosity_erg_g,+r.viscosity)
   close(+c.direct_lw_loss_H_fraction,+r.forward,1e-25)
 }
 assert.equal(children.length,60)
 const split=samples[11].split
 close(split.weights,0.012962001420064312)
 close(split.values[0],0.0003379251913713638)
 close(split.values[1],0.040334298030131915)
 await page.evaluate(()=>jump(0))
 assert(!(await page.textContent("#cellNote")).includes("percentage points"))
 assert.equal(await page.locator("#cells tr").count(),9)
 await page.selectOption("#parentPick","26")
 assert.equal(await page.locator("#cells tr").count(),4)
 console.log("Verified 60 cells and exported shell 22",show)
}
async function checkWork(page,width){
 const names={...labels,t4:"4× T"}
 const measured=await page.evaluate(keys=>keys.map(({case:name,k,last,step})=>{
   const s=series[["base","flat","t2","t4"].indexOf(name)]
   const {rows,inner,outer}=rangeHistory(s,+k,+last)
   const row=rows[step-1]
   return {mass:outer-inner,time:row.time,time_lo:row.time_lo,
     ...Object.fromEntries(components.map(([id],i)=>[id,row.values[i]]))}
 }),work)
 for(const [i,row] of work.entries()){
   const got=measured[i]
   for(const [key,value] of Object.entries(got)){
     if(key==="time"||key==="time_lo")assert.equal(value,+row[key])
     else close(value,+row[key])
   }
 }
 await page.click("#pairEnd")
 await page.selectOption("#loShell","21")
 await page.selectOption("#hiShell","22")
 assert((await page.textContent("#rangeNote")).includes("3.152%"))
 assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth),width)
 const [download]=await Promise.all([page.waitForEvent("download"),page.click("#saveRange")])
 const rows=parse(fs.readFileSync(await download.path(),"utf8"))
 for(const [name,label] of Object.entries(names)){
   const times=rows.filter(r=>r.grid===label)
   const expected=(energyHistory||work).filter(r=>r.case===name&&r.k==="21"&&r.last==="22")
   assert.equal(times.length,+expected.at(-1).step)
   if(energyHistory)assert.equal(times.length,expected.length)
   for(const r of expected){
     const csv=times[r.step-1]
     assert.equal(+csv.time_s,+r.time)
     assert.equal(+csv.time_lo_s,+r.time_lo)
     assert.equal(csv.contract.length,64)
     close(csv.outer_g-csv.inner_g,+r.mass)
     for(const k of ["compression","viscosity","stored","continuum","line","error"])
       close(+csv[k+"_erg_g"],+r[k])
   }
 }
 await page.selectOption("#parentPick","22")
 await page.click("#oneShell")
 assert((await page.textContent("#rangeNote")).includes("47.61%"))
 await page.selectOption("#component","2")
 assert((await page.textContent("#rangeNote")).includes("Viscous heat"))
 await page.selectOption("#hiShell","19")
 assert.equal(await page.inputValue("#loShell"),"19")
 await page.evaluate(()=>jump(0))
 assert((await page.textContent("#rangeNote")).includes("identical times"))
 console.log(width,work.length,"energy comparisons and",rows.length,"exported steps")
}
async function check(browser,width){
 const page=await browser.newPage({viewport:{width,height:850},hasTouch:width<500})
 const errors=[]
 page.on("pageerror",e=>errors.push(e.message))
 await page.goto(new URL("mesh.html",process.argv[2]).href)
 await page.waitForFunction(()=>!busy&&series.length===4)
 const time=Number(expected[0].time)
 const results=await page.evaluate(t=>{
   $("follow").checked=false
   choose(t)
   if(selection!==t)throw Error("Missing audited time")
   return series.slice(0,-1).map(s=>Array.from({length:100},(_,j)=>{
     const ref=parentSample(series[3],snapshot(series[3]),j+1)
     return crossing(s,j+1,ref)
   }))
 },time)
 let checked=0
 for(const row of expected){
   const item=results[Object.keys(labels).indexOf(row.case)][row.k-1]
   assert.equal(item.count,+row.crossings)
   if(item.count!==1){
     assert.equal(item.pair.length,0)
     continue
   }
   const point=item.pair[row.side==="low"?0:1]
   assert.equal(point.step,+row.step)
   close(time-point.time,+row.dt)
   for(const key of ["rho","pressure","T","h2","u"]){
     const fine=+row["fine_"+key]
     const delta=+row["delta_"+key]
     close(point[key],fine+delta*(["rho","pressure"].includes(key)?fine:1),Math.abs(fine))
   }
   checked++
 }
 assert(checked>0)
 await page.evaluate(()=>{
   $("shell").value=44 // original parent 19
   $("shell").dispatchEvent(new Event("input"))
 })
 assert((await page.textContent("#densityRef")).includes("shell 19 "))
 assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth),width)
 const shown=await page.locator("#arrivals tr").last().locator("td").allTextContents()
 assert.equal(shown[0],"2× T")
 const [download]=await Promise.all([page.waitForEvent("download"),page.click("#exportPhase")])
 const records=parse(fs.readFileSync(await download.path(),"utf8"))
 const ref=records.find(r=>r.role==="reference")
 assert.equal(+ref.time_s,time)
 assert.equal(+ref.parent,19)
 const t2=records.filter(r=>r.grid==="2× T")
 for(const [j,side] of ["lower","upper"].entries()){
   const rec=t2.find(r=>r.role===side)
   const expectedRow=expected.find(r=>r.k==="19"&&r.case==="t2"&&r.side===(j?"high":"low"))
   assert.equal(+rec.step,+expectedRow.step)
   assert.equal(+ref.time_s-Number(rec.time_s),+expectedRow.dt)
   const pressure=+ref.pressure_dyn_cm2
   close((+rec.pressure_dyn_cm2-pressure)/pressure,+expectedRow.delta_pressure)
   checkDisplay(shown[2].split("\n")[j],+expectedRow.dt)
   checkDisplay(shown[3].split("\n")[j],100*expectedRow.delta_pressure)
 }
 await page.evaluate(()=>jump(0))
 assert(await page.isDisabled("#exportPhase"))
 if(children)await checkChildren(page)
 if(work)await checkWork(page,width)
 assert.deepEqual(errors,[])
 console.log(width,checked,"matched samples",shown)
 await page.close()
}
;(async()=>{
 const browser=await chromium.launch({args:["--renderer-process-limit=1","--disable-gpu"]})
 try{for(const width of [390,1100])await check(browser,width)}
 finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1})
