// Check mobile replay on the real surface transitions of Runs 106–108.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const [base,events,html] = process.argv.slice(2);
const [keys,...lines] = fs.readFileSync(events,"utf8").trim().split("\n").map(l=>l.split(","));
const rows = lines.map(line=>Object.fromEntries(keys.map((k,i)=>[k,Number(line[i])])));
(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    for (const [nz,run] of [[101,"run106"],[137,"run107"],[209,"run108"]]) {
      const page = await browser.newPage({viewport:{width:375,height:812},isMobile:true,hasTouch:true});
      const errors = [];
      page.on("pageerror",e=>errors.push(String(e)));
      const url = new URL(base);
      url.searchParams.set("run",run);
      if(html) await page.route(url.href,route=>route.fulfill({path:html,contentType:"text/html"}));
      await page.goto(url.href);
      await page.waitForFunction(()=>window.__ready);
      const group = rows.filter(r=>r.nz===nz);
      assert(group.length>=2);
      for (const row of group) {
        const result = await page.evaluate(({step,run})=>{
          const {RUNS,ST,seek} = window.__ex;
          if (ST.run!==run) throw Error("Unexpected run");
          const frames = RUNS[run].frames;
          const i = frames.findIndex(f=>f.s.step===step);
          if(i<0) throw Error("Missing frame "+step);
          seek(i);
          const s = frames[i].s;
          return [s.central_criterion,s.has_protostar,s.R_accretion_shock,s.centre_growth_ff];
        },{step:row.step,run});
        assert.equal(result[0],row.central);
        assert.equal(result[1],row.formed);
        if(row.formed) assert.equal(result[2],row.sonic_Rsun);
        else assert(!Number.isFinite(result[2]));
        assert(Math.abs(result[3]-row.density_rate)<1e-12);
        const chips = await page.textContent("#chips");
        assert(chips.includes("Protostar criterion"+(row.formed?"met":"unmet")));
        assert(chips.includes("Central density and H₂ test"+(row.central?"met":"unmet")));
      }
      assert.deepEqual(errors,[]);
      console.log(run,group.length,"verified frames");
      await page.close();
    }
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
