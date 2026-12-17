// Compare the LW history export and all shell values to independent checkpoint denominators.
const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const {execFileSync}=require("node:child_process");
const {download}=require("./explorer_numeric_csv.cjs");
const [base,root]=process.argv.slice(2);
const probe=`import json,sys
from pathlib import Path
from check_cloud_lw_steps import steps
print(json.dumps(list(steps(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))),allow_nan=False))`;

// Two logarithmic factors in the molecule density and one normal Float32 abundance.
const allowance=10**(2*2**-20)/(1-2**-24)-1;
(async()=>{
  const browser=await chromium.launch({args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    for (const [run,first,last] of [["run93",125,147],["run94",169,178]]) {
      const refs=JSON.parse(execFileSync("python3",["-B","-c",probe,root+"/"+run,first,last]));
      const page=await browser.newPage({viewport:{width:390,height:810},hasTouch:true});
      const url=new URL(base);
      url.search=new URLSearchParams({run,view:"lw-step",step:last});
      await page.goto(url.href);
      await page.waitForFunction(()=>window.__ready);
      assert.equal(await page.inputValue("#ty"),"lw_peak_step");
      const values=await page.evaluate(([lo,hi])=>RUNS[ST.run].frames.filter(f=>f.s.step>=lo&&f.s.step<=hi)
        .map(f=>[f.s.step,Array.from(f.f.lw_fraction_per_step)]),[first,last]);
      const history=new Map((await download(page,"#trackCSV")).map(r=>[r.step,r]));
      assert.equal(values.length,refs.length);
      let maxError=0,count=0;
      function check(v,ref) {
        assert(Number.isFinite(v)&&Math.abs(v-ref)<=ref*allowance);
        if(ref) maxError=Math.max(maxError,Math.abs(v-ref)/ref);
      }
      for(const [i,[r,expected]] of refs.entries()){
        const [step,actual]=values[i];
        assert.equal(step,r.step);
        assert.equal(actual.length,r.lw_step_zones);
        actual.forEach((v,j)=>check(v,expected[j]));
        count+=actual.length;
        const sample=history.get(step);
        check(sample.lw_peak_step,r.lw_peak_step);
        assert.equal(sample.lw_step_zones,r.lw_step_zones);
        assert.equal(sample.lw_peak_shell,r.lw_peak_shell);
      }
      console.log(run,count,maxError,allowance);
      await page.close();
    }
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
