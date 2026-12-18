// node test/explorer_parcel_response.cjs URL_WITH_RUN ZONES_CSV STEP FACE [CANDIDATE_HTML]
const {chromium} = require("playwright");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const [url,file,step,face,candidate] = process.argv.slice(2);
const lines = fs.readFileSync(file,"utf8").trim().split(/\r?\n/);
const names = lines.shift().split(",");
const zones = lines.map(line=>Object.fromEntries(line.split(",").map((v,i)=>[names[i],+v])))
  .filter(row=>row.step===+step);
const target=new URL(url);
for (const [key,value] of Object.entries({view:"convection",field:"parcel_cp",step,zone:face})) target.searchParams.set(key,value);

(async()=>{
  const browser=await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page=await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    if (candidate) await page.route(target.href,r=>r.fulfill({path:candidate,contentType:"text/html"}));
    await page.goto(target.href);
    await page.waitForFunction(()=>window.__ready);
    assert.deepEqual(errors,[]);
    assert.equal(await page.inputValue("#field"),"parcel_cp");
    assert.equal(+await page.inputValue("#zone"),+face);
    const state=await page.evaluate(()=>{
      const {RUNS,ST}=window.__ex;
      const {f,s}=RUNS[ST.run].frames[ST.i];
      const fields=["parcel_cp","parcel_delta"];
      const readouts=fields.map(key=>{
        const i=PANELS.findIndex(p=>p.c[0][0]===key);
        return PANELS[i].face && document.querySelector("#profileValue"+i).textContent;
      });
      const gaps=parcelResponse({logT:[2,2,2,2],logrho:[-4,-4,-4,-4],parcel_theta:[0,1,NaN,1],
        parcel_flux:[1,0,0,1],parcel_speed:[1,0,1,1],parcel_deficit:[1,2,3,4]});
      return {step:s.step,readouts,cp:Array.from(f.parcel_cp),delta:Array.from(f.parcel_delta),
        gapCheck:gaps.parcel_cp.every(Number.isNaN) && gaps.parcel_delta[1]===2 &&
          [0,2,3].every(i=>Number.isNaN(gaps.parcel_delta[i]))};
    });
    assert.equal(state.step,+step);
    assert(state.gapCheck);
    assert(state.readouts.every(s=>s && s.includes("R☉")));
    let measured=0;
    for(let i=1;i<zones.length;i++){
      const a=zones[i-1], b=zones[i], j=a.k-1;
      assert.equal(b.k,a.k+1);
      // Two rounded log inputs for rho and T, three rounded factors
      // in the flux inversion. Leave room for double precision arithmetic.
      const logs=Math.max(...[a,b].map(z=>Math.abs(Math.log(z.T))+Math.abs(Math.log(z.rho))));
      const tolerance=Math.expm1((2*logs+5)*2**-23);
      if(Number.isFinite(state.delta[j])){
        assert(Math.abs(state.delta[j]/((a.delta+b.delta)/2)-1)<tolerance,"delta at "+a.k);
      }
      if(a.speed<=0){
        assert(Number.isNaN(state.cp[j]),"speed at "+a.k);
      }else if(a.flux!==0){
        assert(Math.abs(state.cp[j]/((a.cp+b.cp)/2)-1)<tolerance,"cp at "+a.k);
        measured++;
      }
    }
    assert(measured>0);
    const k=+face-1;
    for(const values of [state.cp,state.delta]) assert(Number.isFinite(values[k]));
    assert.equal(+await page.textContent("#sample"),+state.cp[k].toPrecision(9));
    const pending=page.waitForEvent("download");
    await page.tap("#profileCSV");
    const rows=fs.readFileSync(await (await pending).path(),"utf8").trimEnd().split(/\r?\n/);
    const columns=rows.shift().replaceAll('"',"").split(",");
    for(const [key,x] of [["parcel_cp",state.cp[k]],["parcel_delta",state.delta[k]]]){
      const j=columns.indexOf(key);
      assert(j>=0);
      assert.equal(+rows[k].split(",")[j],x);
      assert.equal(rows.at(-1).split(",")[j],"");
    }
    await page.tap("#trackZone");
    assert.equal(await page.inputValue("#ty"),"@zone");
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    assert.deepEqual(errors,[]);
    console.log({step,face,measured,cp:state.cp[k],delta:state.delta[k]});
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
