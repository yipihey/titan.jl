// Exercise a real published bundle, including one append and a failed read.
const {chromium}=require("playwright")
const assert=require("node:assert/strict")
const fs=require("node:fs")
const [base,history,shot,endpoint]=process.argv.slice(2)
const labels={t8:"8× T",g8:"8× G",m4:"4× H₂",m8:"8× H₂"}
function parse(text){
 const [header,...rows]=text.trim().split("\n")
 const keys=header.split(",")
 return rows.map(row=>{
   const parts=row.split(",")
   assert.equal(parts.length,keys.length)
   return Object.fromEntries(parts.map((x,i)=>[keys[i],x]))
 })
}
const expected=parse(fs.readFileSync(history,"utf8")).filter(r=>+r.time<=80000)
const trials=parse(fs.readFileSync(require("node:path").join(require("node:path").dirname(history),"attempts.csv"),"utf8"))
async function run(browser,width){
 const page=await browser.newPage({viewport:{width,height:900},hasTouch:width<500})
 const errors=[]
 page.on("pageerror",e=>errors.push(e.message))
 // Withhold one complete record, then use the real prefix response.
 let phase="prefix",sent=0
 await page.route("**/data/front/4.bin",async route=>{
   if(phase==="failure")return route.fulfill({status:503,body:"Unavailable"})
   const response=await route.fetch()
   const bytes=await response.body()
   const headers={...response.headers()}
   const stride=+headers["x-titan-stride"]
   delete headers["content-encoding"]
   delete headers["content-length"]
   let body=bytes
   if(phase==="prefix"){
     assert(bytes.length>=2*stride)
     body=bytes.subarray(0,bytes.length-stride)
     sent=body.length
   }else{
     assert.equal(+headers["x-titan-offset"],sent)
     assert.equal(bytes.length,stride)
   }
   await route.fulfill({status:200,headers,body})
 })
 await page.goto(new URL("front.html",base).href)
 await page.waitForFunction(()=>!busy&&$("status").textContent.includes("Verified"),null,{timeout:12000})
 phase="append"
 const counts=await page.evaluate(async()=>{
   const old=series.at(-1),n=old.frames.length
   await refresh()
   const s=series.at(-1)
   if(s.frames.length!==n+1||s.frames[n-1]!==old.frames[n-1])throw Error("Append lost prior samples")
   const heat=s.frames.reduce((sum,h)=>sum+h.zones[20].viscosity,0)
   if(heat!==s.frames[n].zones[20].viscositySum)throw Error("Incorrect accumulated heat")
   if(document.documentElement.scrollWidth>innerWidth)throw Error("Horizontal overflow")
   if($("quantity").selectedIndex!==3||$("axis").value!=="inner"||+$("shell").value!==1)throw Error("Initial probe")
   for(let k=1;k<=100;k++){
     const pick=parentSpan(s,k),idx=pick.start+pick.count-1
     const mass=s.frames[0].zones[idx].mass
     for(const grid of series){
       const j=probe(grid,idx)
       if(coordinate(grid,j+1)!==k||Math.abs(grid.frames[0].zones[j].mass/mass-1)>64*Number.EPSILON)throw Error("Boundary "+k)
     }
   }
   return series.map(s=>s.frames.length)
 })
 assert.equal(await page.locator("#motion").isVisible(),true)
 if(endpoint){
   const samples=await page.evaluate(()=>series.map(s=>{
     const last=s.frames.at(-1)
     if(last.time!==meta.target||last.time_lo!==0)throw Error("Incomplete comparison")
     return Array.from({length:100},(_,j)=>parentSample(s,last,j+1))
   }))
   const rows=parse(fs.readFileSync(endpoint,"utf8"))
   assert.equal(rows.length,400)
   for(const [i,ref] of rows.entries()){
     const grid=Math.floor(i/100),k=i%100,actual=samples[grid][k]
     assert.equal(ref.case,Object.keys(labels)[grid])
     assert.equal(+ref.k,k+1)
     for(const key of ["mass","u"])assert.equal(actual[key],+ref[key])
     // Each mean sums at most eight positive terms twice. Allow
     // rounding in both sums and division against Python math.fsum.
     for(const key of ["rho","pressure","T","h2"]){
       const v=+ref[key]
       assert(Math.abs(actual[key]-v)<=16*Number.EPSILON*Math.abs(v),ref.case+" "+ref.k+" "+key)
     }
   }
   assert.match(await page.locator("#status").textContent(),/complete interval/)
 }
 const audit=await page.evaluate(()=>series.map(s=>s.frames.map(h=>[h.work,h.lw_largest,h.lw_alone,h.retry_above,h.retry_lw_alone])))
 for(const [i,name] of Object.keys(labels).entries()){
   const rows=trials.filter(r=>r.case===name)
   for(const r of rows.filter(r=>r.accepted==="True")){
     const retries=rows.filter(a=>a.step===r.step&&a.accepted==="False")
     const sum=key=>retries.reduce((x,a)=>x+Number(a[key]),0)
     assert.deepEqual(audit[i][r.step-1],[+r.above_target,+r.lw_largest,+r.lw_alone,sum("above_target"),sum("lw_alone")])
   }
 }
 await page.selectOption("#diagnostic",{label:"Only LW energy failed · accepted attempt · count"})
 assert.match(await page.locator("#diagnosticNote").textContent(),/force balance/)
 if(shot)await page.screenshot({path:shot+"-"+width+".png",fullPage:true})
 for(const k of [1,9,10]){
   await page.selectOption("#parentPick",String(k))
   const [download]=await Promise.all([page.waitForEvent("download"),page.click("#exportMotion")])
   const rows=parse(fs.readFileSync(await download.path(),"utf8"))
   for(const name of new Set(expected.map(r=>r.case))){
     const reference=expected.filter(r=>r.case===name&&+r.k===k)
     const data=rows.filter(r=>r.grid===labels[name])
     assert.equal(data.length,reference.length)
     for(const [i,r] of reference.entries()){
       const a=data[i]
       for(const [field,key] of Object.entries({time_s:"time",time_lo_s:"time_lo",step:"step",face:"face",u_cm_s:"u",r_cm:"radius",p_in_dyn_cm2:"p_in",p_out_dyn_cm2:"p_out"}))
         assert.equal(+a[field],+r[key])
       assert(Math.abs(+a.enclosed_g/+r.mass-1)<=64*Number.EPSILON)
     }
     const cells=await page.locator("#extrema tr").nth(Object.keys(labels).indexOf(name)).locator("td").allTextContents()
     const hi=reference.reduce((a,b)=>+a.u>=+b.u?a:b)
     assert.equal(+cells[3],Math.round(+hi.time))
     assert.equal(cells[4],reference.filter(r=>+r.u>0).length+"/"+reference.length)
   }
 }
 await page.selectOption("#parentPick","22")
 assert.equal(await page.locator("#cells tr").count(),28)
 await page.fill("#cutoff","1")
 assert(await page.locator("#exportMotion").isDisabled())
 await page.click("#commonEnd")
 assert.equal(await page.locator("#extrema tr").count(),4)
 assert(!(await page.locator("#extrema").textContent()).includes("—"))
 await page.selectOption("#quantity","5")
 assert(await page.evaluate(()=>series.every(s=>Array.from({length:205},(_,j)=>{
   const k=probe(s,j),m=probeMass(j),z=s.frames[0].zones
   return (z[k-1]?.mass??0)<m&&m<=z[k].mass
 }).every(Boolean))))
 phase="failure"
 await page.evaluate(async()=>{const old=series;await refresh();if(old!==series)throw Error("Lost verified data")})
 assert.match(await page.locator("#status").textContent(),/Retaining last verified data/)
 assert.deepEqual(errors,[])
 await page.close()
 console.log(width,counts,"frames, all boundaries, mass probes, face exports and append verified")
}
;(async()=>{
 const browser=await chromium.launch({args:["--renderer-process-limit=1","--disable-gpu"]})
 try{for(const width of [390,1100])await run(browser,width)}
 finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1})
