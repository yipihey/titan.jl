// Verify exported bytes, shared shell indices and distinct output times on real data.
const {chromium}=require("playwright")
const assert=require("node:assert/strict")
const fs=require("node:fs")
const path=require("node:path")
const [url,results,shot]=process.argv.slice(2)
function read(name){
 const [first,...lines]=fs.readFileSync(path.join(results,name+".csv"),"utf8").trim().split("\n")
 const fields=first.split(",")
 return lines.map(line=>Object.fromEntries(line.split(",").map((x,i)=>[fields[i],x])))
}
const profiles=read("shells"),summary=read("summary"),history=read("history"),sources=read("sources")
async function run(browser,width){
 const page=await browser.newPage({viewport:{width,height:890},hasTouch:width<500})
 const errors=[]
 page.on("pageerror",err=>errors.push(err.message))
 await page.goto(url)
 const text=id=>page.locator("#"+id).textContent()
 const select=(id,value)=>page.selectOption("#"+id,value)
 const at=async n=>page.locator("#index").evaluate((slider,n)=>{
   slider.value=n-1
   slider.dispatchEvent(new Event("input"))
 },n)
 assert.equal(await page.locator("#summary tr").count(),6)
 const final=history.filter(r=>r.run==="c5").at(-1)
 assert.ok((await text("valueA")).includes(Number(final.e).toExponential(6)))
 assert.ok((await text("diff")).includes("A − B"))
 const top=async()=>page.locator("#chart").evaluate(e=>e.getBoundingClientRect().top+scrollY)
 const y=await top()
 await at(2)
 assert.ok((await text("diff")).includes("nearest"))
 await page.click("#next")
 assert.equal(await page.inputValue("#index"),"2")
 assert.equal(await top(),y)
 if(shot)await page.screenshot({path:shot+"-"+width+".png",fullPage:true})
 for(const row of summary){
   await select("left",row.run)
   const list=history.filter(r=>r.run===row.run)
   for(const field of ["e","h2","hd","T","dt","work","L","whole","max_e"]){
     await select("field",field)
     const value=Number(list.at(-1)[field])/(field==="dt"?31557600:1)
     assert.ok((await text("valueA")).includes(value.toExponential(6)),field)
   }
 }
 await select("left","c5")
 await select("mode","shells")
 await at(84)
 for(const f of ["e","h2","hd","T","rho","u","dp","lw","ir","defect","proxy","forward"]){
   await select("field",f)
   for(const [id,run] of [["A","c5"],["B","n32"]]){
     const row=profiles.find(r=>r.run===run&&r.k==="84")
     assert.ok((await text("value"+id)).includes(Number(row[f]).toExponential(6)),f)
   }
 }
 const source=sources.find(r=>r.run==="c5"&&r.k==="84")
 assert.ok((await text("terms")).includes(Number(source.H).toExponential(3)))
 assert.equal((await text("terms")).split("—").length,8)
 await select("right","c10")
 assert.equal((await text("terms")).includes("—"),false)
 assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true)
 for(const name of ["history","summary","shells","differences","sources"]){
   const pending=page.waitForEvent("download")
   await page.getByText(name+".csv",{exact:true}).click()
   const download=await pending
   assert.deepEqual(fs.readFileSync(await download.path()),fs.readFileSync(path.join(results,name+".csv")))
 }
 assert.deepEqual(errors,[])
 await page.close()
 console.log(width,"px, six schedules, all fields and five CSV exports passed")
}
;(async()=>{
 const browser=await chromium.launch({args:["--renderer-process-limit=1","--disable-gpu"]})
 try{for(const width of [390,1100])await run(browser,width)}
 finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1})
