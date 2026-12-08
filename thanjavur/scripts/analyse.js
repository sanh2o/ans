const fs=require("node:fs");
const path=require("node:path");
const assert=require("node:assert/strict");
const m=require("../app/model.js");
const dir=path.join(__dirname,"../data");
const dates=m.dates(2026), rows=[], checks=[], summaries=[];
const rounded=v=>v.toFixed(5);
function writeCSV(name,headers,body){fs.writeFileSync(path.join(dir,name),[headers,...body].map(row=>row.join(",")).join("\n")+"\n");}
for(const date of dates){
  const time=m.transit(date), sun=m.solar(date,time);
  const p=m.project(sun,61);
  assert(Math.abs(p.east)<1e-7);
  assert(Math.abs(p.north-61*Math.tan((10.784-sun.dec)*Math.PI/180))<1e-7);
  rows.push([date,rounded(time),m.clock(time),rounded(sun.alt),rounded(sun.dec),...m.heights.map(h=>rounded(m.project(sun,h).north)),m.baseClass(0,p.north),m.inPlanSquare(0,p.north)]);
}
writeCSV("noon-2026.csv",["date_IST","transit_minute_IST","transit_HHMM_IST","alt_deg","dec_deg","north_m_H59_82","north_m_H61","north_m_H65","north_m_H66","bearing_independent_H61","in_square_20deg_H61"],rows);
for(const h of m.heights){
  const out=dates.map(date=>{const p=m.project(m.solar(date,m.transit(date)),h);return {date,n:p.north,w:m.baseClass(0,p.north),inside:m.inPlanSquare(0,p.north)};});
  const outside=out.filter(v=>v.w.startsWith("outside")),inside=out.filter(v=>v.w.startsWith("inside"));
  summaries.push([h,outside.length,inside.length,365-outside.length-inside.length,out.filter(v=>!v.inside).length,outside.filter(v=>v.date<"2026-06").at(-1).date,outside.find(v=>v.date>"2026-06").date]);
}
writeCSV("footprint-sensitivity.csv",["height_m","outside_any_axis_days","inside_any_axis_days","bearing_sensitive_days","outside_20deg_days","last_winter_outside_spring","first_outside_autumn"],summaries);
const raw=fs.readFileSync(path.join(dir,"horizons-2026.txt"),"utf8").split("$$SOE")[1].split("$$EOE")[0].trim().split("\n");
assert.equal(raw.length,dates.length);
raw.forEach((line,i)=>{
  const [stamp,,,az,alt]=line.split(",").map(s=>s.trim());
  const date=new Date(stamp.replace(" ","T").replace(/-(\w{3})-/,(_,v)=>"-"+String("Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split(" ").indexOf(v)+1).padStart(2,"0")+"-")+":00Z").toISOString().slice(0,10);
  assert.equal(date,dates[i]);const r=Math.PI/180, scale=-61/Math.tan(Number(alt)*r);
  const jp={east:scale*Math.sin(Number(az)*r),north:scale*Math.cos(Number(az)*r)};
  const p=m.project(m.solar(date,730),61);
  const error=Math.hypot(p.east-jp.east,p.north-jp.north);
  checks.push([date,rounded(jp.east),rounded(jp.north),rounded(p.east),rounded(p.north),rounded(error)]);
  assert(error<0.1);
});
writeCSV("ephemeris-check.csv",["date","JPL_east_m","JPL_north_m","model_east_m","model_north_m","difference_m"],checks);
const errors=checks.map(v=>+v[5]);
console.log("Max, RMS error (m)",Math.max(...errors),Math.sqrt(errors.reduce((a,e)=>a+e*e,0)/365));
console.table(summaries);
console.table(rows.filter(r=>["03-20","04-18","06-21","08-25","09-23","12-21","12-22"].includes(r[0].slice(5))));
console.log("closest spring and summer transits",...[rows.slice(60,150),rows.slice(195,270)].map(v=>v.reduce((a,b)=>Math.abs(+a[6])<Math.abs(+b[6])?a:b)[0]));
