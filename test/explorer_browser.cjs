// Optional end-to-end test with a real managed, snap-every-step run.
// node test/explorer_browser.cjs URL RUN_DIRECTORY [FINAL_STEP]
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const { chromium } = require("playwright");

async function openFirstRun(page,url) {
  await page.goto(url);
  await page.waitForFunction(() => window.__ready);
  await page.selectOption("#run","run1");
  // A different default run may have loaded first on the live server.
  await page.waitForFunction(() => window.__ex.ST.run === "run1" &&
      window.__ex.RUNS.run1 && document.querySelector("#key").textContent.includes("run1"));
}

async function test(browser, url, root, target) {
  const page = await browser.newPage({ viewport: { width: 1300, height: 900 } });
  const errors = [];
  page.on("pageerror", err => errors.push(String(err)));
  page.on("console", msg => { if (msg.type() === "error" && !msg.text().includes("409")) errors.push(msg.text()); });
  await openFirstRun(page,url);
  const seen = new Set();
  if (target) {
    const deadline = Date.now() + 600000;
    while (Date.now() < deadline) {
      await page.evaluate(() => window.__ex.refresh());
      const step = await page.evaluate(() => window.__ex.RUNS.run1.frames.at(-1)?.s.step);
      if (step != null && !seen.has(step)) {
        console.log("Observed step", step);
        seen.add(step);
      }
      if (step === +target) break;
      await page.waitForTimeout(3000);
    }
    assert(seen.has(+target));
  }
  const read = name => fs.readFileSync(path.join(root, name));
  const meta = JSON.parse(read("export/frames.json"));
  const data = read("export/frames.f32");
  const ledger = read("conservation.csv").toString().trim().split("\n").slice(1);
  const history = await page.evaluate(() => window.__ex.RUNS.run1.frames.map(fr => fr.s));
  assert.equal(history.length, meta.frames.length);
  for (const [i, frame] of meta.frames.entries()) {
    meta.scalars.forEach((k,j) => assert.equal(Number.isNaN(history[i][k]) ? null : history[i][k], frame.s[j]));
    const step = history[i].step;
    const row = ledger.map(line => line.split(",").map(Number)).find(v => v[0] === step);
    if (row) assert.equal(history[i].imbalance, row[4]);
    else assert(Number.isNaN(history[i].imbalance));
  }
  const rawProfile = await page.evaluate(() => {
    const R = window.__ex.RUNS.run1;
    return R.frames.flatMap(fr => R.meta.fields.flatMap(([key]) => Array.from(fr.f[key])));
  });
  assert.equal(rawProfile.length*4, data.length);
  rawProfile.forEach((x,i) => assert.equal(x,data.readFloatLE(4*i)));
  await page.selectOption("#ty","imbalance");
  await page.click("#pin");
  await page.click("#prev");
  assert.match(await page.textContent("#key"), /pinned/);
  assert.equal(await page.locator("#frame").inputValue(), String(meta.frames.length - 2));
  await page.click("#next");
  await page.click("#pin");
  const f = meta.frames.at(-1);
  const field = key => meta.fields.findIndex(([k]) => k === key);
  const value = (j,z) => data.readFloatLE(f.off + 4 * (j*f.n + z));
  const equilibriumRatio = z => 10 ** (4*(value(field("logT"),z)-value(field("logTrad"),z)));
  await page.selectOption("#field","lte_energy_ratio");
  await page.fill("#zone","2");
  assert.equal(Number(await page.textContent("#sample")), Number(equilibriumRatio(1).toPrecision(9)));
  assert.match(await page.evaluate(()=>window.__ex.RUNS.run1.desc.cv_Q),/positive into gas/);
  const ratio = z => {
    const g = value(field("mom_gravity"),z), net = value(field("mom_net"),z);
    return g === 0 ? NaN : Math.abs(net/g);
  };
  const support = (term,z) => {
    const g = value(field("mom_gravity"),z);
    return g === 0 ? NaN : value(field(term),z)/Math.abs(g);
  };
  for (const key of ["pressure","radiation"]) {
    await page.selectOption("#field",key+"_support");
    await page.fill("#zone","2");
    assert.equal(Number(await page.textContent("#sample")), Number(support("mom_"+key,1).toPrecision(9)));
    await page.fill("#zone",String(f.n));
    assert.equal(await page.textContent("#sample"),"Unavailable");
  }
  await page.selectOption("#field","relative_momentum");
  await page.fill("#zone","2");
  assert.equal(Number(await page.textContent("#sample")), Number(ratio(1).toPrecision(9)));
  for (const key of ["logr","logm","logT","mom_gravity","mom_pressure","mom_net"]) {
    await page.selectOption("#field", key);
    await page.fill("#zone","2");
    assert.equal(Number(await page.locator("#sample").textContent()), Number(value(field(key),1).toPrecision(9)));
  }
  await page.fill("#zone",String(f.n));
  assert.equal(await page.textContent("#sample"), "Unavailable");
  await page.selectOption("#xax","zone");
  await page.fill("#xmax",String(f.n - 0.5));
  await page.locator("#pc0").click();
  const chosen = Number(await page.locator("#zone").inputValue());
  assert(chosen > 1 && chosen < f.n);
  const download = async button => {
    const [file] = await Promise.all([page.waitForEvent("download"), page.click(button)]);
    return fs.readFileSync(await file.path(),"utf8").trimEnd().split("\r\n");
  };
  const profile = await download("#profileCSV");
  assert.equal(profile.length, f.n+1);
  const columns = JSON.parse("[" + profile[0] + "]").slice(6);
  const derivedKeys = ["lte_energy_ratio","pressure_support","radiation_support","relative_momentum"];
  for (const key of derivedKeys) assert(columns.includes(key));
  for (let z=0; z<f.n; z++) {
    const row = profile[z+1].split(",").slice(6);
    assert.equal(row.length,columns.length);
    const sample = key => {
      const x = row[columns.indexOf(key)];
      return x==="" ? NaN : Number(x);
    };
    const derived = derivedKeys.map(sample);
    assert.deepEqual(derived,[equilibriumRatio(z),support("mom_pressure",z),support("mom_radiation",z),ratio(z)]);
    meta.fields.forEach(([key],j) => assert.equal(sample(key), value(j,z)));
  }
  const track = await download("#trackCSV");
  assert.equal(track.length, history.length + 1);
  const keys = JSON.parse("[" + track[0] + "]").slice(3);
  history.forEach((s,i) => {
    const row = track[i+1].split(",").slice(3);
    assert.equal(row.length, keys.length);
    keys.forEach((key,j) => assert.equal(row[j] === "" ? NaN : Number(row[j]), s[key]));
  });
  if (await page.locator('#ovr option[value="run2"]').count()) {
    await page.selectOption("#ovr","run2");
    await page.waitForFunction(() => document.querySelector("#key").textContent.includes("run2"));
    await page.selectOption("#mtch","time");
    await page.waitForFunction(() => document.querySelector("#key").textContent.includes("offset"));
  }
  assert.equal(await page.textContent("#warning"), "");
  await page.setViewportSize({width:390,height:844});
  assert(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
  assert.deepEqual(errors, []);
  console.log("Checked", rawProfile.length, "loaded values,", f.n*meta.fields.length, "exported profile samples and", history.length, "history rows.");
  await page.close();

  const phone = await browser.newPage({ viewport:{width:375,height:812}, isMobile:true, hasTouch:true });
  phone.on("pageerror", err => errors.push(String(err)));
  await openFirstRun(phone,url);
  await phone.selectOption("#xax","zone");
  await phone.selectOption("#field","mom_gravity");
  await phone.locator("#pc0").tap();
  const zone = Number(await phone.inputValue("#zone"));
  assert(zone > 1 && zone < f.n);
  assert.equal(Number(await phone.textContent("#sample")),Number(value(field("mom_gravity"),zone-1).toPrecision(9)));
  for (const action of ["#prev","#next","#refreshbtn"]) {
    await phone.tap(action);
    assert((await phone.textContent("#profileValue0")).startsWith("zone " + zone + " "));
  }
  await phone.selectOption("#xax","logr");
  assert((await phone.textContent("#profileValue0")).startsWith("zone " + zone + " "));
  assert(await phone.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
  assert.deepEqual(errors, []);
  await phone.close();
}
(async () => {
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try { await test(browser,...process.argv.slice(2)); }
  finally { await browser.close(); }
})().catch(err => {console.error(err); process.exitCode = 1;});
