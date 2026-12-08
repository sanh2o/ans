"""Rebuild all results from the archived local inputs. Standard-library Python 3."""
import random, csv, datetime as dt, json, math, statistics as st
from collections import defaultdict
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'
def read_csv(name):
    with (DATA/name).open(newline='') as f:return list(csv.DictReader(f))
def save_csv(name,rows):
    with (DATA/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
def quantile(values,p):
    v=sorted(values);i=(len(v)-1)*p;lo=math.floor(i);return v[lo]+(i-lo)*(v[math.ceil(i)]-v[lo])
def band(value,reference):
    if value<quantile(reference,1/3):return 'dry'
    if value>quantile(reference,2/3):return 'wet'
    return 'middle'
def window(year,start,end):
    a=dt.date.fromisoformat(f'{year}-{start}');b=dt.date.fromisoformat(f'{year}-{end}')
    return [a+dt.timedelta(days=i) for i in range((b-a).days+1)]
def ridge(train,x,penalty=1.0):
    # Standardize each feature inside the expanding training set; unpenalised intercept.
    means=[st.mean(row[j] for row,y in train) for j in (0,1)]
    scales=[st.pstdev(row[j] for row,y in train) for j in (0,1)]
    def transform(v):return [(v[j]-means[j])/scales[j] for j in (0,1)]
    ymean=st.mean(y for _,y in train)
    zz=[(transform(row),y-ymean) for row,y in train]
    aa=sum(v[0]**2 for v,_ in zz)+penalty;bb=sum(v[1]**2 for v,_ in zz)+penalty
    ab=sum(v[0]*v[1] for v,_ in zz);a=sum(v[0]*y for v,y in zz);b=sum(v[1]*y for v,y in zz)
    det=aa*bb-ab*ab;v=transform(x)
    return max(0,ymean+((bb*a-ab*b)*v[0]+(aa*b-ab*a)*v[1])/det)
def main():
    power=json.loads((DATA/'power-daily.json').read_text())['properties']['parameter']
    rain,soil=[{dt.datetime.strptime(k,'%Y%m%d').date():v for k,v in power[key].items()} for key in ('PRECTOTCORR','GWETTOP')]
    assert len(rain)==len(soil)==16436 and all(v>=0 for v in rain.values()) and all(0<=v<=1 for v in soil.values())
    imd={dt.date.fromisoformat(r['date']):float(r['mm']) for r in read_csv('imd-cell.csv')}
    assert len(imd)==2922
    gauges=defaultdict(list)
    for r in read_csv('sumerpur-gauge.csv'):
        gauges[dt.date.fromisoformat(r['source_timestamp'][:10])].append(float(r['mm']))
    assert all(v>=0 for values in gauges.values() for v in values)
    cues={int(r['year']):r for r in read_csv('nesting-evidence.csv')}
    years=list(range(1981,2026))
    rows=[];train=[];casts=[]
    for y in years:
        season=window(y,'06-01','09-30');may=window(y,'05-01','05-31');week=may[-7:];three=window(y,'06-17','06-19')
        target=sum(rain[d] for d in season);x=[sum(rain[d] for d in may),st.mean(soil[d] for d in week)]
        if len(train)>=20:
            old=[r for _,r in train];clim=st.mean(old);recent=st.mean(old[-10:]);wx=ridge(train,x)
            casts.append(dict(year=y,actual_mm=target,climatology_mm=clim,weather_mm=wx,clim_abs_error=abs(target-clim),weather_abs_error=abs(target-wx),recent_mean_mm=recent,recent_abs_error=abs(target-recent)))
        train.append((x,target))
        rows.append(dict(year=y,season_mm=target,may_rain_mm=x[0],may25_31_wetness=x[1],june17_19_mm=sum(rain[d] for d in three),without_three_mm=target-sum(rain[d] for d in three)))
    historical=[r for r in rows if r['year']<=2010]
    ref=[r['season_mm'] for r in historical];ref_cut=[r['without_three_mm'] for r in historical]
    for r in rows:r.update(band=band(r['season_mm'],ref),without_three_band=band(r['without_three_mm'],ref_cut))
    def gauge_report(days):
        available=[gauges[d] for d in days if d in gauges]
        return dict(reported_days=len(available),days_in_window=len(days),multirow_days=sum(len(v)>1 for v in available),conflict_days=sum(len(set(v))>1 for v in available),recorded_min_sum=sum(min(v) for v in available),recorded_max_sum=sum(max(v) for v in available))
    cases=[]
    for y in range(2016,2024):
        periods=[('June–September','06-01','09-30')]
        if y==2018:periods.append(('Published 2018 window','06-27','08-21'))
        if y==2023:periods.extend([('Biparjoy window','06-17','06-19'),('Published late window','07-10','09-10'),('After 16 July observation','07-17','09-10')])
        for name,start,end in periods:
            days=window(y,start,end)
            signal=cues[y]['site_height_signal']
            if y==2023 and start>='07-10':signal='low (16 July)'
            power_ref=[sum(rain[d] for d in window(base,start,end)) for base in range(1981,2011)]
            cases.append(dict(year=y,window=name,start=str(days[0]),end=str(days[-1]),nest_signal=signal,power_window_band=band(sum(rain[d] for d in days),power_ref),power_ref_low=quantile(power_ref,1/3),power_ref_high=quantile(power_ref,2/3),power_mm=sum(rain[d] for d in days),imd_mm=sum(imd[d] for d in days),**gauge_report(days)))
    for y in range(2016,2024):
        row=next(r for r in rows if r['year']==y);row['signal']=cues[y]['site_height_signal']
    for r in rows:r.setdefault('signal','outside study')
    mae=lambda key:st.mean(v[key] for v in casts)
    metric={'weather_mae':mae('weather_abs_error'),'climatology_mae':mae('clim_abs_error'),'recent_mae':mae('recent_abs_error'),'weather_wins':sum(r['weather_abs_error']<r['clim_abs_error'] for r in casts),'years_tested':len(casts),'dry_cut':quantile(ref,1/3),'wet_cut':quantile(ref,2/3),'without_cut':[quantile(ref_cut,p) for p in (1/3,2/3)],'weather_bias':st.mean(r['weather_mm']-r['actual_mm'] for r in casts)}
    # Paired circular moving-block resampling describes uncertainty in the error difference.
    diffs=[v['weather_abs_error']-v['clim_abs_error'] for v in casts]
    rng=random.Random(20261205);boot=[];n=len(diffs)
    for _ in range(10000):
        sample=[]
        while len(sample)<n:
            start=rng.randrange(n)
            sample.extend(diffs[(start+j)%n] for j in range(3))
        boot.append(st.mean(sample[:n]))
    metric['mae_difference_ci']=[quantile(boot,p) for p in (.025,.975)]
    ref2=[r['season_mm'] for r in rows if 1986<=r['year']<=2015]
    metric['alternate_reference_cuts']=[quantile(ref2,p) for p in (1/3,2/3)]
    for r in rows:r['band_1986_2015']=band(r['season_mm'],ref2)
    def clean(r):return {k:round(v,5) if isinstance(v,float) else v for k,v in r.items()}
    rows=list(map(clean,rows));cases=list(map(clean,cases));casts=list(map(clean,casts))
    save_csv('seasons.csv',rows);save_csv('window-checks.csv',cases);save_csv('hindcasts.csv',casts)
    result=dict(metrics=metric,seasons=rows,windows=cases,hindcasts=casts)
    (DATA/'summary.json').write_text(json.dumps(metric,indent=2)+'\n')
    (ROOT/'app/dataset.js').write_text('const study = '+json.dumps(result,ensure_ascii=False,separators=(',',':'))+';\n')
    print(json.dumps(metric,indent=2))
if __name__=='__main__':main()
