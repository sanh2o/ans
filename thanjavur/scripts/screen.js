const m=require("../app/model.js"),fs=require("fs");
const rows=JSON.parse(fs.readFileSync(require("node:path").join(__dirname,"../data/commons-metadata.json"),"utf8"));
const selected=[], timed=rows.filter(r=>/^\d{4}-\d\d-\d\d[ T]\d\d:\d\d/.test(r[1]));
for(const [title,s] of timed){
 const date=s.slice(0,10),t=Number(s.slice(11,13))*60+Number(s.slice(14,16))+(Number(s.slice(17,19))||0)/60;
 const noon=m.transit(date),p=m.project(m.solar(date,noon),61),offset=t-noon;
 if(Math.abs(offset)<=15 && p.north>21.214) selected.push({title,s,offset,north:p.north});
}
console.log(timed.length,selected);
fs.writeFileSync(require("node:path").join(__dirname,"../data/photo-candidates.json"),JSON.stringify(selected));
