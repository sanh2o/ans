"""Extract only the Sumerpur station and nearest IMD grid cell from downloaded originals."""
import argparse, calendar, csv, datetime as dt, hashlib, json, math, struct
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
def extract(source):
    manifest={}
    def digest(p):
        manifest[p.name]=hashlib.sha256(p.read_bytes()).hexdigest()
    records=[]
    for f in ['8b73ccfb.csv','3ec27a2d.csv']:
        p=source/f
        digest(p)
        with p.open(encoding='utf-8-sig',newline='') as stream:
            for row in csv.DictReader(stream):
                if row['Station']!='Sumerpur':continue
                stamp=dt.datetime.strptime(row['Data Acquisition Time'],'%d-%m-%Y %H:%M')
                records.append([f,row['SlNo'],row['Station'],row['District'],row['Tehsil'],row['Latitude'],row['Longitude'],stamp.isoformat(timespec='minutes'),row['Manual Daily Rainfall (mm)']])
    with (DATA/'sumerpur-gauge.csv').open('w',newline='') as out:
        w=csv.writer(out);w.writerow(['archive','source_row','station','district_as_published','tehsil_as_published','latitude','longitude','source_timestamp','mm']);w.writerows(records)
    # IMD lists the longitude index fastest in each daily record.
    nx,ny=135,129
    ix=round((73.0823-66.5)/.25);iy=round((25.1526-6.5)/.25)
    with (DATA/'imd-cell.csv').open('w',newline='') as out:
        w=csv.writer(out);w.writerow(['date','latitude','longitude','mm'])
        for year in range(2016,2024):
            p=source/f'{year}.grd';digest(p)
            buf=p.read_bytes();days=365+calendar.isleap(year)
            assert len(buf)==4*nx*ny*days,(year,len(buf))
            for i in range(days):
                offset=4*((i*ny+iy)*nx+ix)
                val=struct.unpack_from('<f',buf,offset)[0]
                assert math.isfinite(val) and 0<=val<=2000,(year,i,val)
                w.writerow([dt.date(year,1,1)+dt.timedelta(days=i),6.5+iy*.25,66.5+ix*.25,round(val,5)])
    (DATA/'upstream-sha256.json').write_text(json.dumps(manifest,indent=2)+'\n')
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('download_directory',type=Path)
    extract(parser.parse_args().download_directory)
