"use strict";
const byId = id => document.getElementById(id);
const date = byId("date");
const radius = byId("radius");
const canvas = byId("plot");
let selectedDay = date.value;

function drawProfile(fullWidth) {
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  const scale = window.devicePixelRatio || 1;
  canvas.width = width * scale;
  canvas.height = height * scale;
  const ctx = canvas.getContext("2d");
  ctx.scale(scale, scale);
  const left = 43, right = width - 16, top = 14, bottom = height - 49;
  const x = mm => left + (mm + 180) / 360 * (right - left);
  const y = light => bottom - light * (bottom - top);
  ctx.fillStyle = "#75543e";
  ctx.fillRect(x(-15), top, x(15) - x(-15), bottom - top);
  ctx.font = "12px system-ui";
  for (const light of [0, .5, 1]) {
    ctx.strokeStyle = "#62716a"; ctx.lineWidth = .8;
    ctx.beginPath(); ctx.moveTo(left, y(light)); ctx.lineTo(right, y(light)); ctx.stroke();
    ctx.fillStyle = "#e4d9c4"; ctx.fillText(100 * light + "%", 1, y(light) + 4);
  }
  ctx.strokeStyle = "#ffcf83"; ctx.lineWidth = 3;
  ctx.beginPath(); ctx.moveTo(left, bottom);
  for (const [position, light] of observations.profile) ctx.lineTo(x(position * fullWidth / 2), y(light));
  ctx.lineTo(right, top); ctx.stroke();
  const ticks = width < 450 ? [-150, 0, 150] : [-150,-75,0,75,150];
  ctx.fillStyle = "#e4d9c4"; ctx.textAlign = "center";
  for (const mm of ticks) ctx.fillText(String(mm), x(mm), bottom+17);
  ctx.fillText("Position relative to the shadow centre (mm)", (left+right)/2, height-5);
}
function render() {
  const [clock, offset, seconds, diameter, declination] = observations.days[selectedDay];
  const r = Number(radius.value);
  const radians = Math.PI / 180;
  const fullWidth = r * 1000 * diameter / 3600 * radians / Math.cos(declination * radians);
  byId("clock").textContent = clock;
  byId("offset").textContent = Math.abs(offset).toFixed(2) + " minutes behind IST";
  byId("width").textContent = fullWidth.toFixed(1) + " mm";
  byId("duration").textContent = seconds.toFixed(1) + " s";
  byId("speed").textContent = (r * 1000 * 2 * Math.PI / 86400).toFixed(3) + " mm/s";
  byId("rval").value = r.toFixed(2) + " m";
  byId("caption").textContent = "Gold traces the fraction of direct sunlight reaching the scale. The shaded strip is 30 mm wide, centred on the edge. Changing the radius changes width and speed in the same proportion.";
  canvas.setAttribute("aria-label","Modelled direct sunlight increases from zero to full across "+fullWidth.toFixed(1)+" mm. The midpoint receives 50 percent.");
  drawProfile(fullWidth);
}
date.addEventListener("change", () => {
  if (!Object.hasOwn(observations.days, date.value)) {
    date.value = selectedDay;
    byId("date-status").textContent = "Choose a date from 1 January through 31 December 2026. The previous date is shown.";
    return;
  }
  selectedDay = date.value;
  byId("date-status").textContent = "";
  render();
});
radius.addEventListener("input", render);
byId("reset").addEventListener("click", () => {radius.value = "15.15"; render();});
window.addEventListener("resize", render);
render();
