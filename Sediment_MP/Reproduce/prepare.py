from pathlib import Path
import sys
import openpyxl
import pandas as pd
import numpy as np

def read_data(book):
    wb=openpyxl.load_workbook(book,read_only=True,data_only=True)
    it=wb['Observations'].values
    d=pd.DataFrame(it,columns=next(it))
    wb.close()
    assert d.columns[9]=='Items/kg dry sediment' and d.columns[16]=='Observation ID'
    d.columns=['id','dt','lat','lon','sea','depth','method','mp','unit','y','env','hab','type','doi','paper','repo','obs','loc','locality','rep','dry','count','lo','hi','top','btm','core','ids','n','unc','err','mass','coord','notes','title','mesh','filt','noaa','dep','fib','sid','etopo','evidence','result','mat']
    assert d.obs.is_unique
    return d

def stations(d):
    t=d.loc[d.y.notna() & d.lat.abs().lt(81)].copy()
    t['date']=t.dt.astype('string').str.extract(r'^(\d{4}(?:-\d\d(?:-\d\d)?)?)',expand=False)
    t['depth_used']=t.depth.fillna(t.etopo)
    k=['lat','lon','date','depth_used']
    t['station_id']=t.groupby(k,dropna=False,sort=False).obs.transform('first')
    u=t.drop_duplicates('station_id')[['station_id',*k]].rename(columns={'depth_used':'depth'})
    return t,u

if __name__=='__main__':
    t,u=stations(read_data(sys.argv[1]))
    print('Input rows:',len(t),'Extraction requests:',len(u))
    u.to_csv('stations.csv',index=False)
    t.to_pickle('input.pkl')
