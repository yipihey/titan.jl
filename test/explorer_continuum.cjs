// node test/explorer_continuum.cjs EXPLORER_URL radiation_budget.csv
// Select a contiguous, every-step run in the URL. The first frame is the origin.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {chromium} = require("playwright");
const [url,file] = process.argv.slice(2);
function csv(path) {
  const [header,...rows] = fs.readFileSync(path,"utf8").trim().split(/\r?\n/);
  const keys = header.replaceAll('"',"").split(",");
  return rows.map(line=>Object.fromEntries(line.split(",").map((v,i)=>[keys[i],v])));
}
const records = csv(file);
async function check(browser, mobile) {
  const page = await browser.newPage({viewport:{width:mobile?375:1280,height:812},isMobile:mobile,hasTouch:mobile});
  const errors = [];
  page.on("pageerror",e=>errors.push(String(e)));
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready);
  await page.evaluate(()=>window.__ex.seek(0));
  assert(await page.isVisible("#continuumBudget"));
  assert.match(await page.textContent("#continuumNote"),/No accepted/);
  for (const name of ["radiation_relative","radiation_group","radiation_centre_group1_erg"]) {
    await page.selectOption("#ty",name,{timeout:3000});
    assert.match(await page.textContent("#chemNote"),/unweighted energy residuals/);
    assert(await page.isVisible("#chemNote"));
  }
  const [download] = await Promise.all([page.waitForEvent("download"),page.click("#trackCSV")]);
  const rows = csv(await download.path());
  assert.equal(rows.length, records.length+1);
  assert.equal(rows[0].radiation_relative,"");
  let checked = 0;
  for (const [i,expected] of records.entries()) {
    const row = rows[i+1];
    assert.equal(Number(row.step),Number(expected.step));
    for (const key of Object.keys(expected)) {
      if (key==="step" || key==="dt_s") continue;
      const value=Number(expected[key]), d=row["radiation_"+key];
      if (!Number.isFinite(value)) assert.equal(d,"");
      else {assert(d!==""); assert.equal(Number(d),value);}
      ++checked;
    }
    await page.evaluate(k=>window.__ex.seek(k),i+1);
    const values = await page.locator("#continuumValues b").allTextContents();
    assert.equal(values[1],expected.shell+" / "+expected.group);
    assert.equal(values[0],await page.evaluate(x=>fmt(x),Number(expected.relative)));
    assert.equal(values[4],await page.evaluate(x=>fmt(x),Number(expected.centre_group1_erg)));
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
  }
  assert(checked>0);
  assert.deepEqual(errors,[]);
  console.log(mobile?"phone":"desktop",checked,"continuum fields, frame selection and history export");
  await page.close();
}
(async()=>{
  const browser = await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {await check(browser,true);await check(browser,false);}
  finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
