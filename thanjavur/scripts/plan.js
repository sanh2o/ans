const fs=require("node:fs"),path=require("node:path"),m=require("../app/model.js");
const p=require("../data/plan-picks.json"), r=Math.PI/180;
const g=2*Math.PI*p.sphere_radius_m*Math.cos(p.latitude_for_scale_deg*r)/(256*2**p.zoom);
const [cx,cy]=p.centre_px, [left,top,right,bottom]=p.north_shrine_box_px;
const sun=m.solar("2026-12-21",m.transit("2026-12-21"));
const [a,b]=p.axis_landmarks_px;
const box={west:(left-cx)*g,east:(right-cx)*g,south:(cy-bottom)*g,north:(cy-top)*g};
const result={metres_per_pixel:g,axis_deg_north_of_east:Math.atan2(a[1]-b[1],b[0]-a[0])/r,box_m:box,centre_px:p.centre_px,solstice_examples:m.heights.map(height=>{
  const v=m.project(sun,height),slope=Math.tan(sun.alt*r);
  return {height_m:height,endpoint_px:[cx,cy-v.north/g],ray_height_near_m:height-box.south*slope,ray_height_far_m:height-box.north*slope};
})};
fs.writeFileSync(path.join(__dirname,"../data/plan-results.json"),JSON.stringify(result,null,2)+"\n");
console.log(result);
fs.writeFileSync(path.join(__dirname,"../app/plan-data.js"),"const planBox = "+JSON.stringify(box)+";\n");
