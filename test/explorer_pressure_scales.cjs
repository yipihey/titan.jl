// node test/explorer_pressure_scales.cjs RUN_URL selected.csv STEP FACE
const {chromium} = require("playwright");
const assert = require("node:assert/strict");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,path,step,zone] = process.argv.slice(2);
const records = read(path);
const sample = records.find(r=>r.step===+step && r.face===+zone);
assert(sample);

(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},hasTouch:true,isMobile:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(e.message));
    const columns = {parcel_pressure_scale:"pressure_scale", parcel_gravity_scale:"gravity_scale",
                     pressure_support:"pressure_g", radiation_support:"radiation_g"};
    for(const [view,field] of [["convection","parcel_pressure_scale"],["forces","radiation_support"]]) {
      const target = new URL(url);
      for(const [k,v] of Object.entries({view,field,step,zone})) target.searchParams.set(k,v);
      await page.goto(target.href);
      await page.waitForFunction(()=>window.__ready);
      assert.equal(await page.inputValue("#field"),field);
      assert.equal(await page.inputValue("#zone"),zone);
      const data = await page.evaluate(({records,keys,field})=>{
        const {RUNS,ST}=window.__ex, frames=RUNS[ST.run].frames;
        const k = PANELS.findIndex(p=>p.c.some(([key])=>key===field));
        const bounds=document.getElementById("pcard"+k).getBoundingClientRect();
        const invalid = parcelAccelerations({parcel_deficit:[1,NaN,2,3],mom_gravity:[-2,3,NaN,4],
                                            mom_pressure:[-4,3,0,6]});
        const gaps = Number.isNaN(invalid.parcel_pressure_scale[1]) &&
          Number.isNaN(invalid.parcel_gravity_scale[2]) && invalid.parcel_pressure_scale[2]===0 &&
          Number.isNaN(invalid.parcel_gravity_scale[3]) && Number.isNaN(invalid.parcel_pressure_scale[3]);
        const values = records.map(({step,face})=>{
          const {f}=frames.find(fr=>fr.s.step===step);
          return keys.map(key=>f[key][face-1]);
        });
        return {step:frames[ST.i].s.step,visible:bounds.top<innerHeight && bounds.bottom>0,gaps,values};
      },{records,keys:Object.keys(columns),field});
      assert(data.visible && data.gaps);
      assert.equal(data.step,+step);
      const csv = await download(page,"#profileCSV");
      for (const [i,key] of Object.keys(columns).entries()) {
        for(const [m,r] of records.entries()){
          const a = data.values[m][i], b = r[columns[key]];
          // A product or quotient of two rounded Float32 inputs.
          // Exclude zero division. Subnormals need a separate error bound.
          const limit = 2*2**-24/(1-2**-24)+Number.EPSILON;
          assert(Number.isFinite(a) && Math.abs(a-b)<=Math.abs(b)*limit, JSON.stringify({r,key,a,b}));
          if (r===sample) assert.equal(csv[r.face-1][key],a);
        }
        assert(Number.isNaN(csv.at(-1)[key]));
      }
      await page.tap("#trackZone");
      assert.equal(await page.inputValue("#ty"),"@zone");
    }
    assert.deepEqual(errors,[]);
    console.log("Verified both mobile links, four signed fields, track selection and profile CSV",records.length);
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
