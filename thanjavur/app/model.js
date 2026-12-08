// Solar coordinates from USNO. East and north are positive, units are metres.
const ShadowModel = (() => {
  const rad = Math.PI / 180;
  const site = {latitude: 10.784, longitude: 79.132, utcOffset: 330};
  const heights = [59.82, 61, 65, 66];
  function solar(date, minuteIST) {
    const midnight = Date.parse(date + "T00:00:00Z");
    const days = midnight / 86400000 - 10957.5 + (minuteIST - site.utcOffset) / 1440;
    const g = (357.529 + 0.98560028 * days) * rad;
    const q = (280.459 + 0.98564736 * days) % 360;
    const L = (q + 1.915 * Math.sin(g) + 0.020 * Math.sin(2 * g)) * rad;
    const obliq = (23.439 - 0.00000036 * days) * rad;
    const ra = Math.atan2(Math.cos(obliq) * Math.sin(L), Math.cos(L)) / rad;
    const eot = 4 * (((q - ra + 540) % 360) - 180);
    const dec = Math.asin(Math.sin(obliq) * Math.sin(L));
    const hour = (minuteIST - site.utcOffset + 4 * site.longitude + eot - 720) / 4 * rad;
    const lat = site.latitude * rad;
    const east = -Math.cos(dec) * Math.sin(hour);
    const north = Math.cos(lat) * Math.sin(dec) - Math.sin(lat) * Math.cos(dec) * Math.cos(hour);
    const up = Math.sin(lat) * Math.sin(dec) + Math.cos(lat) * Math.cos(dec) * Math.cos(hour);
    return {east,north,up,eot,dec:dec/rad,alt:Math.asin(Math.min(1,up))/rad};
  }
  function transit(date) {
    let minute = 720;
    for (let i=0; i<4; i++) {
      minute = 720 + site.utcOffset - 4*site.longitude - solar(date,minute).eot;
    }
    return minute;
  }
  function project(sun,height) {
    if (sun.up <= 0) return null;
    return {east:-height*sun.east/sun.up,north:-height*sun.north/sun.up};
  }
  // Tower axis points approximately 20 degrees north of east on north-up imagery.
  const bearing = 20 * rad;
  function baseClass(east,north,side=30) {
    const r = Math.hypot(east,north);
    if (r > side / Math.sqrt(2)) return "outside for every bearing";
    if (r <= side / 2) return "inside for every bearing";
    return "depends on bearing";
  }
  function inPlanSquare(east,north) {
    return Math.max(Math.abs(east*Math.cos(bearing)+north*Math.sin(bearing)),
      Math.abs(north*Math.cos(bearing)-east*Math.sin(bearing))) <= 15;
  }
  function clock(minute) {
    const m=Math.round(minute);
    return String(Math.floor(m/60)).padStart(2,"0")+":"+String(m%60).padStart(2,"0");
  }
  function dates(year) {
    const rows=[];
    for(let t=Date.UTC(year,0,1);new Date(t).getUTCFullYear()===year;t+=86400000)
      rows.push(new Date(t).toISOString().slice(0,10));
    return rows;
  }
  return {solar,transit,project,site,heights,baseClass,inPlanSquare,clock,dates};
})();
if (typeof module !== "undefined" && module.exports) module.exports = ShadowModel;
