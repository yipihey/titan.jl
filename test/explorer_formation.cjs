// node test/explorer_formation.cjs URL central.csv integrated.csv
// Use scripts/cloud_chemistry.py with its default and --zone integrated.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");
const {read,download} = require("./explorer_numeric_csv.cjs");
const [url,centre,cloud] = process.argv.slice(2);
(async()=>{
  const browser = await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded","--disable-background-networking"]});
  try {
    const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
    const errors = [];
    page.on("pageerror",e=>errors.push(String(e)));
    const target = new URL(url);
    target.searchParams.set("view","h2-formation");
    await page.goto(target.href);
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#ty"),"@formation",JSON.stringify(errors));
    assert(await page.isVisible("#formationInfo"));
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    const history = new Map((await download(page,"#trackCSV")).map(v=>[v.step,v]));
    const central = new Map(read(centre).map(v=>[v.step,v]));
    const references = read(cloud);
    assert(references.length);
    let maxNet = 0, maxFraction = 0, crossing = null;
    for (const r of references) {
      const s = history.get(r.step), c = central.get(r.step);
      assert(s && c && c.zone===1);
      assert.equal(s.centre_neutral_over_net,c.neutral/c.net);
      const prev = central.get(r.step-1);
      if (history.has(r.step-1) && prev?.neutral>0 && prev.neutral<=prev.hm && c.neutral>c.hm && c.hm>0)
        crossing ??= [r.step-1,r.step];
      assert(Math.abs(s.cloud_net_s-r.net_s)<=s.cloud_net_roundoff_s);
      assert.equal(s.cloud_neutral_over_net,s.cloud_neutral_s/s.cloud_net_s);
      maxNet = Math.max(maxNet,Math.abs(s.cloud_net_s/r.net_s-1));
      maxFraction = Math.max(maxFraction,Math.abs(s.cloud_neutral_over_net-r.neutral_s/r.net_s));
      // Independently bound log-radius errors for each channel using
      // spherical volumes at the saved outer interfaces.
      const bounds = await page.evaluate(step=>{
        const {RUNS,ST}=window.__ex;
        const f=RUNS[ST.run].frames.find(v=>v.s.step===step).f;
        return ["hm","neutral","net"].map(name=>{
          let previous=0, error=0;
          for (const [i,z] of f.logr_o.entries()) {
            const spacing=2**(Math.floor(Math.log2(Math.abs(z)))-23);
            const radiusError=4*Math.PI/3*(6.957e10*10**z)**3*Math.expm1(3*Math.LN10*spacing/2);
            error+=Math.abs(f["h2_rate_"+name][i])*(radiusError+previous);
            previous=radiusError;
          }
          return error;
        });
      },r.step);
      for (const [i,k] of ["hm_s","neutral_s","net_s"].entries())
        assert(Math.abs(s["cloud_"+k]-r[k])<=bounds[i],k+" step "+r.step);
    }
    const bracket = await page.textContent("#formationBracket");
    if (crossing) assert(bracket.includes(crossing.join(" and ")),bracket);
    else assert.match(bracket,/No upward crossing/);
    await page.selectOption("#ty","cloud_net_s");
    assert(!(await page.isVisible("#formationInfo")));
    await page.click("#formationCompare");
    assert.equal(await page.inputValue("#ty"),"@formation");
    const box = await page.locator("#track").boundingBox();
    for (const x of [0.2,0.5,0.98]) {
      await page.mouse.move(box.x+box.width*x,box.y+box.height/2);
      assert.deepEqual(await page.locator("#track").boundingBox(),box);
      assert.match(await page.textContent("#trv"),/centre .*cloud .*central nH/);
    }
    await page.evaluate(async()=>{await window.__ex.refresh()});
    assert.equal(await page.inputValue("#ty"),"@formation");
    const synthetic = await page.evaluate(()=>{
      function example(rate,outer=Math.log10(2)) {
        return cloudChemistry({logr_o:[0,outer],h2_rate_hm:[1,1],
          h2_rate_neutral:[2,0],h2_rate_net:rate}).cloud_neutral_over_net;
      }
      return [example([1,0]),example([-1,0]),example([7,-1]),example([1,NaN]),example([1,2],0),
        formationBracket([1,3].map(step=>({s:{step,centre_neutral_over_hm:step/2}})))];
    });
    assert.deepEqual(synthetic.slice(0,5),[2,-2,NaN,NaN,NaN]);
    assert.match(synthetic[5],/No upward crossing/);
    assert.deepEqual(errors,[]);
    console.log({frames:references.length,maxNet,maxFraction,bracket});
  } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
