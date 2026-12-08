"use strict";
const el=id=>document.getElementById(id);
const color={power:"#23676d",imd:"#c08142",recent:"#5d658d",clim:"#818b82",weather:"#aa563c",grid:"#d5dccc"};
let mode="cases",year=2023;
const mm=n=>n.toLocaleString("en",{minimumFractionDigits:1,maximumFractionDigits:1});
const summaryRows=study.windows.filter(w=>w.window==="June–September");
function legend(items){
  el("legend").replaceChildren(...items.map(([name,col])=>{const s=document.createElement("span"),i=document.createElement("i");i.style.background=col;s.append(i,name);return s;}));
}
function values(items){
  el("values").replaceChildren(...items.flatMap(([name,val])=>{const t=document.createElement("dt"),v=document.createElement("dd");t.textContent=name;v.textContent=val;return[t,v];}));
}
function fillTable(head,rows){
  const table=el("data-table");table.replaceChildren();
  for(const [i,r] of [head,...rows].entries()){const tr=table.insertRow();for(const t of r){const cell=document.createElement(i?"td":"th");cell.textContent=t;tr.append(cell);}}
}
function selections(){
  const ys=mode==="cases"?summaryRows:study.hindcasts;
  el("year").replaceChildren(...ys.map(r=>new Option(r.year,r.year)));el("year").value=year;
  el("window-wrap").hidden=mode!=="cases";
  const periods=study.windows.filter(r=>r.year===year);
  el("window").replaceChildren(...periods.map(w=>new Option(w.window,w.window)));
}
function render(){
  const cases=mode==="cases";
  const season=study.seasons.find(v=>v.year===year),wx=study.hindcasts.find(v=>v.year===year);
  for(const id of ["cases","wx"])el(id).setAttribute("aria-pressed",String(mode===id));
  el("chart-title").textContent=cases?"Rainfall during the field study":"Rainfall against three forecasts";
  el("subtitle").textContent="June–September · mm";
  if(cases){
    const row=study.windows.find(r=>r.year===year&&r.window===el("window").value);
    el("readout").textContent={high:"Higher nesting sites",low:"Lower nesting sites",unverified:"Nest height unverified"}[season.signal];
    el("cue").textContent=({2017:"The AMS account reports higher sites on average. The forecast issue date is unspecified.",2018:"The field account describes low sites across the breeding season. Their timing relative to 1 June is unclear.",2023:"Five elevated sites were reported in April. The July low-site observation concerned a later window."})[year]||"A year-specific nest-height signal could not be verified from the accessible material.";
    if(row.nest_signal.startsWith("low (")) {
      el("readout").textContent="Low site on 16 July";
      el("cue").textContent=row.start<"2023-07-16"?"This window begins six days before the July nest observation. Its POWER rainfall falls in the middle historical third.":"This window begins the day after the July nest observation. Its POWER rainfall falls in the dry historical third.";
    }
    const g=mm(row.recorded_min_sum)+(row.conflict_days?"–"+mm(row.recorded_max_sum):"");
    const reported={
      "Published 2018 window":"200 mm",
      "Biparjoy window":"625 mm",
      "Published late window":"67 mm (text dates)"
    }[row.window];
    const sourceRow=reported?[["Published account",reported]]:[];
    values([...sourceRow,["POWER grid",mm(row.power_mm)+" mm"],["IMD grid",mm(row.imd_mm)+" mm"],["Filed gauge readings",g+" mm"],["Gauge dates present",row.reported_days+" / "+row.days_in_window],["Conflicting dates",row.conflict_days],["POWER historical third",row.power_window_band]]);
    legend([["NASA POWER",color.power],["IMD",color.imd]]);
    el("guide").textContent="Choose a year on the chart. The bars cover the full season. The selector gives shorter published windows for 2018 and 2023.";
    el("finding").textContent="Three seasons match the reported direction";
    el("explain").textContent="The published examples identify high nests in 2017 and early 2023 and low nests in 2018. These years were wet, wet and dry respectively on the POWER record. Only the April 2023 account clearly dates the height signal before June. The gauge figures sum filed dates only. The range reflects conflicting entries. The archive’s administrative labels also disagree with its coordinates.";
    fillTable(["Year","Nest site","POWER (mm)","IMD (mm)"],summaryRows.map(r=>[r.year,r.nest_signal,mm(r.power_mm),mm(r.imd_mm)]));
  }else{
    el("readout").textContent=year+" hindcast";
    el("cue").textContent="All forecasts use earlier years. The weather model adds May rain and late-May surface wetness. Outcomes and predictors use the NASA POWER grid.";
    values([["Seasonal rainfall",mm(wx.actual_mm)+" mm"],["Prior-years mean",mm(wx.climatology_mm)+" mm"],["Previous 10 years",mm(wx.recent_mean_mm)+" mm"],["May-weather forecast",mm(wx.weather_mm)+" mm"]]);
    legend([["Seasonal rainfall",color.power],["Prior-years mean",color.clim],["Previous 10 years",color.recent],["May-weather forecast",color.weather]]);
    el("guide").textContent="Each forecast uses only years preceding the selected season. The test spans 2001–2025.";
    el("finding").textContent="What a nest observation would have to improve";
    el("explain").textContent="Mean absolute error was "+mm(study.metrics.climatology_mae)+" mm for the prior-years mean and "+mm(study.metrics.weather_mae)+" mm for the May-weather model. The previous 10 years’ mean scored "+mm(study.metrics.recent_mae)+" mm. Scoring a bird-enhanced model requires a series of nest measurements recorded before the rains, including quiet and failed seasons.";
    fillTable(["Year","Rainfall (mm)","Prior mean (mm)","10-year mean (mm)","May weather (mm)"],study.hindcasts.map(r=>[r.year,mm(r.actual_mm),mm(r.climatology_mm),mm(r.recent_mean_mm),mm(r.weather_mm)]));
  }
  draw();
}
function draw(){
  const canvas=el("plot"),w=canvas.clientWidth,h=canvas.clientHeight,k=devicePixelRatio||1;canvas.width=w*k;canvas.height=h*k;
  const c=canvas.getContext("2d");c.scale(k,k);c.font="12px Arial";
  const cases=mode==="cases",rows=cases?summaryRows:study.hindcasts;
  const maxVal=Math.max(...rows.flatMap(row=>cases?[row.imd_mm,row.power_mm]:[row.actual_mm,row.weather_mm,row.climatology_mm,row.recent_mean_mm]));
  const top=Math.ceil(maxVal/300)*300,L=43,R=w-8,T=16,B=h-28,step=(R-L)/rows.length,X=i=>L+(i+.5)*step,Y=v=>B-(B-T)*v/top;
  for(let v=0;v<=top;v+=300){const y=Y(v);c.strokeStyle=color.grid;c.beginPath();c.moveTo(L,y);c.lineTo(R,y);c.stroke();c.fillStyle="#46605d";c.fillText(String(v),4,y+4);}
  rows.forEach((r,i)=>{const x=X(i);if(r.year===year){c.fillStyle="#dfd5b855";c.fillRect(x-step*.48,T,step*.96,B-T);}
    if(cases){for(const [v,dx,col] of [[r.power_mm,-.32,color.power],[r.imd_mm,.01,color.imd]]){c.fillStyle=col;c.fillRect(x+dx*step,Y(v),step*.31,B-Y(v));}}
    if(cases||i%5===0||i===rows.length-1){c.fillStyle="#334e4c";c.textAlign="center";c.fillText(w<440?"’"+String(r.year).slice(2):String(r.year),x,B+18);c.textAlign="left";}
  });
  if(!cases)for(const [key,col] of [["actual_mm",color.power],["climatology_mm",color.clim],["recent_mean_mm",color.recent],["weather_mm",color.weather]]){
    c.beginPath();c.strokeStyle=col;c.lineWidth=key==="actual_mm"?2.6:1.8;
    rows.forEach((r,i)=>i?c.lineTo(X(i),Y(r[key])):c.moveTo(X(i),Y(r[key])));c.stroke();
  }
}
for(const id of ["wx","cases"])el(id).onclick=()=>{mode=id;if(mode==="cases"&&(year<2016||year>2023))year=2023;selections();render();};
el("year").onchange=()=>{year=Number(el("year").value);selections();render();};el("window").onchange=render;
el("plot").onclick=e=>{const box=e.target.getBoundingClientRect(),rows=mode==="cases"?summaryRows:study.hindcasts;const i=Math.max(0,Math.min(rows.length-1,Math.floor((e.clientX-box.left-43)/(box.width-51)*rows.length)));year=rows[i].year;selections();render();};
window.addEventListener("resize",draw);selections();render();
