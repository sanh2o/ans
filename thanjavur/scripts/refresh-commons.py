import json,urllib.request,urllib.parse,datetime,math
from pathlib import Path
args=dict(action="query",format="json",generator="geosearch",ggscoord="10.7828|79.1318",ggsradius=450,ggsnamespace=6,ggslimit=500,prop="imageinfo",iiprop="timestamp|extmetadata",iiextmetadatafilter="DateTimeOriginal|DateTime|ObjectName",iilimit=1)
rows=[]
for n in range(15):
    u="https://commons.wikimedia.org/w/api.php?"+urllib.parse.urlencode(args)
    j=json.load(urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"TempleShadowGeometry/1.0 (architectural research)"}),timeout=25))
    for p in j.get("query",{}).get("pages",{}).values():
        ii=p.get("imageinfo",[{}])[0]; m=ii.get("extmetadata",{})
        rows.append([p["title"],m.get("DateTimeOriginal",{}).get("value",""),m.get("DateTime",{}).get("value","")])
    if "continue" not in j: break
    args.update(j["continue"])
(Path(__file__).resolve().parents[1]/"data"/"commons-metadata.json").write_text(json.dumps(rows,ensure_ascii=False))
print(len(rows),rows[:3])
