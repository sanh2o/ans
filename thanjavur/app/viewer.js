"use strict";
const el=id=>document.getElementById(id);
const model=ShadowModel;
const dates=model.dates(2026);
const perMetre=dates.map(date=>model.project(model.solar(date,model.transit(date)),1).north);
const colors={text:"#385246",grid:"#d8ded3",base:"#526e5d",dot:"#ba6515",shrine:"#9c594e"};
function setup(id){
  const canvas=el(id),w=canvas.clientWidth,h=canvas.clientHeight,scale=window.devicePixelRatio||1;
  canvas.width=Math.round(w*scale);canvas.height=Math.round(h*scale);
  const c=canvas.getContext("2d");c.scale(scale,scale);c.font="12px Arial";return {c,w,h};
}
function line(c,x,y,X,Y,color,width=1){
  c.beginPath();c.strokeStyle=color;c.lineWidth=width;c.moveTo(x,y);c.lineTo(X,Y);c.stroke();
}
function plan(point){
  const {c,w,h}=setup("plan"),s=Math.min((w-52)/100,(h-35)/94);
  const X=x=>w/2+x*s,Y=y=>h*.66-y*s;
  for(let n=-50;n<=60;n+=10){line(c,X(n),8,X(n),h-12,colors.grid);line(c,8,Y(n),w-8,Y(n),colors.grid);}
  c.save();c.translate(X(0),Y(0));c.rotate(-20*Math.PI/180);
  c.fillStyle="#597665";c.fillRect(-15*s,-15*s,30*s,30*s);c.restore();
  c.fillStyle=colors.text;c.fillText("N ↑",12,20);
  const b=planBox;c.fillStyle="#ecdfd6";c.fillRect(X(b.west),Y(b.north),(b.east-b.west)*s,(b.north-b.south)*s);
  c.setLineDash([4,3]);c.strokeStyle=colors.shrine;c.strokeRect(X(b.west),Y(b.north),(b.east-b.west)*s,(b.north-b.south)*s);c.setLineDash([]);
  line(c,X(0),Y(0),X(point.east),Y(point.north),colors.dot,2.5);
  c.beginPath();c.arc(X(point.east),Y(point.north),6,0,2*Math.PI);c.fillStyle=colors.dot;c.fill();c.strokeStyle="white";c.stroke();
  c.fillStyle=colors.text;line(c,12,h-12,12+10*s,h-12,colors.text,2);c.fillText("10 m",13,h-18);
}
function annual(index,H){
  const {c,w,h}=setup("year"),X=i=>36+(w-48)*i/364,Y=n=>12+(h-40)*(50-n)/70;
  c.fillStyle="#e8eee2";c.fillRect(X(0),Y(15),X(364)-X(0),Y(-15)-Y(15));
  for(const n of [-15,0,15,30,45]){line(c,X(0),Y(n),X(364),Y(n),colors.grid);c.fillStyle=colors.text;c.fillText(n,4,Y(n)+4);}
  c.strokeStyle=colors.base;c.lineWidth=2.5;c.beginPath();
  perMetre.forEach((v,i)=>i?c.lineTo(X(i),Y(v*H)):c.moveTo(X(i),Y(v*H)));c.stroke();
  for(const [i,label] of [[0,"Jan"],[90,"Apr"],[181,"Jul"],[273,"Oct"],[344,"Dec"]]){c.fillStyle=colors.text;c.fillText(label,X(i),h-4);}
  line(c,X(index),10,X(index),h-22,"#b98d55");
  c.beginPath();c.arc(X(index),Y(perMetre[index]*H),5,0,2*Math.PI);c.fillStyle=colors.dot;c.fill();
}
function update(){
  const date=el("date").value,index=dates.indexOf(date);
  if(index<0){el("date").setCustomValidity("Choose a date during 2026.");el("date").reportValidity();return;}
  el("date").setCustomValidity("");
  const H=Number(el("height").value),off=Number(el("offset").value),noon=model.transit(date),t=noon+off;
  const sun=model.solar(date,t),p=model.project(sun,H);
  el("offsetLabel").textContent=(off>0?"+":"")+off+" min";
  el("distance").textContent=Math.hypot(p.north,p.east).toFixed(1)+" m from centre";
  el("details").textContent=model.clock(t)+" IST · Sun "+sun.alt.toFixed(1)+"° high. "+Math.abs(p.north).toFixed(1)+" m "+(p.north>=0?"north":"south")+", "+Math.abs(p.east).toFixed(1)+" m "+(Math.abs(p.east)<0.05?"east/west":p.east>0?"east":"west")+".";
  el("status").textContent="Projected point "+(model.inPlanSquare(p.east,p.north)?"inside":"outside")+" the plotted 30 m square. Solar noon is "+model.clock(noon)+" IST.";
  plan(p);annual(index,H);
}
for(const id of ["date","height","offset"])el(id).addEventListener(id==="offset"?"input":"change",update);
document.querySelectorAll("[data-date]").forEach(b=>b.onclick=()=>{el("date").value="2026-"+b.dataset.date;el("offset").value=0;update();});
el("reset").onclick=()=>{el("offset").value=0;update();};
el("year").onclick=e=>{const box=e.target.getBoundingClientRect();el("date").value=dates[Math.min(364,Math.max(0,Math.round((e.clientX-box.left-36)/(box.width-48)*364)))];el("offset").value=0;update();};
window.addEventListener("resize",update);update();
