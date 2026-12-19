// Numeric fields in Titan profile and history CSVs. Text IDs are ignored.
const fs = require("node:fs");
function read(path) {
  const [head,...data] = fs.readFileSync(path,"utf8").trim().split(/\r?\n/);
  const names = head.replaceAll('"',"").split(",");
  return data.map(line=>Object.fromEntries(line.split(",").map((v,i)=>[names[i],v===""?NaN:Number(v)])));
}
async function download(page,id) {
  const [d] = await Promise.all([page.waitForEvent("download"),page.click(id)]);
  return read(await d.path());
}
module.exports = {read,download};
