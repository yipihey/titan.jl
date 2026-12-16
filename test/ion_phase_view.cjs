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
const expected=parse(fs.readFileSync(process.argv[3],"utf8"))
const labels={base:"1×",flat:"2× flat",t2:"2× T"}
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
   assert.equal(+shown[2].split("\n")[j],+Number(expectedRow.dt).toPrecision(3))
   assert.equal(+shown[3].split("\n")[j],+(100*expectedRow.delta_pressure).toPrecision(3))
 }
 await page.evaluate(()=>jump(0))
 assert(await page.isDisabled("#exportPhase"))
 assert.deepEqual(errors,[])
 console.log(width,checked,"matched samples",shown)
 await page.close()
}
;(async()=>{
 const browser=await chromium.launch({args:["--renderer-process-limit=1","--disable-gpu"]})
 try{for(const width of [390,1100])await check(browser,width)}
 finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1})
