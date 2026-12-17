// Run from the verification tree with PYTHONPATH=test:scripts.
// node test/explorer_lw_energy.cjs extracted/steps [candidate.html]
const assert = require("node:assert/strict");
const {execFileSync,spawn} = require("node:child_process");
const {once} = require("node:events");
const {readFileSync} = require("node:fs");
const {chromium} = require("playwright");
const {download} = require("./explorer_numeric_csv.cjs");
const [root, candidate] = process.argv.slice(2);
const probe = `import sys,json,math
from pathlib import Path
from cloud_prefix import pinned_provenance
from compare_cloud_states import read
root=Path(sys.argv[1])
steps=range(422,452)
pinned_provenance(root,root/"pin/prefix.sha256",steps)
result=[]
for n in steps:
    _,_,state=read(root/"ck"/f"ck_{n:09d}.h5",precise=True)
    groups=[state[f"E_{i}"] for i in range(1,7)]
    assert all(min(g)>0 for g in groups)
    # Each log is rounded to Float32. Bound the relative error in
    # numerator and denominator using the largest half spacing.
    half=max(2**(math.frexp(abs(math.log10(x)))[1]-25) for g in groups for x in g)
    values=[v[2]/math.fsum(v) for v in zip(*groups,strict=True)]
    result.append([n,10**(2*half)-1,values])
print(json.dumps(result,allow_nan=False))`;
const refs=JSON.parse(execFileSync("python3",["-B","-c",probe,root]));
(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  const server=spawn("bin/titan",["explore",root+"/export"],{stdio:["ignore","pipe","inherit"]});
  try {
    const [line]=await once(server.stdout,"data");
    const target=new URL(line.toString().trim());
    assert.equal(target.hostname,"127.0.0.1");
    target.search=new URLSearchParams({run:"run1",view:"lw-energy",step:451});
    for(const width of [375,1280]){
      const page=await browser.newPage({viewport:{width,height:812},isMobile:width===375,hasTouch:width===375});
      const errors=[];
      page.on("pageerror",e=>errors.push(String(e)));
      if(candidate) await page.route(target.href,route=>route.fulfill({
        contentType:"text/html; charset=utf-8",body:readFileSync(candidate)}));
      await page.goto(target.href);
      await page.waitForFunction(()=>window.__ready);
      assert.equal(await page.inputValue("#ty"),"lw_peak_energy_fraction");
      const result=await page.evaluate(()=>{
        const {RUNS,ST}=window.__ex;
        const frames=RUNS[ST.run].frames;
        const test={...frames[0].f,logE_1:[NaN]};
        if(!Number.isNaN(lwEnergyFraction(test)[0])) throw Error("Missing group treated as zero");
        return frames.map(({s,f})=>[s.step,Array.from(f.lw_energy_fraction)]);
      });
      const history=await download(page,"#trackCSV"),profile=await download(page,"#profileCSV");
      assert.equal(result.length,refs.length);
      assert.equal(history.length,refs.length);
      assert.equal(profile.length,refs.at(-1)[2].length);
      let worst=0;
      for(const [i,[step,tol,expected]] of refs.entries()){
        const check=(value,ref)=>{
          const error=Math.abs(value/ref-1);
          assert(error<=tol,`step ${step}, relative error ${error} outside ${tol}`);
          worst=Math.max(worst,error);
        };
        assert.equal(result[i][0],step);
        assert.equal(result[i][1].length,expected.length);
        assert.equal(history[i].step,step);
        check(history[i].lw_peak_energy_fraction,Math.max(...expected));
        expected.forEach((v,j)=>{
          check(result[i][1][j],v);
          if(step===451) {
            assert.equal(profile[j].step,step);
            check(profile[j].lw_energy_fraction,v);
          }
        });
      }
      assert.deepEqual(errors,[]);
      console.log(width,"px",result.length,"frames",profile.length,"zones","max relative error",worst);
      await page.close();
    }
  } finally {
    server.kill();
    await browser.close();
  }
})().catch(e=>{console.error(e);process.exitCode=1;});
