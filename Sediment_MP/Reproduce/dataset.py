"""Prepare event means from the supplied observation workbook and station grids."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.cluster.hierarchy import DisjointSet
from sklearn.model_selection import GroupShuffleSplit, GroupKFold
from prepare import stations, read_data

def xyz(lat,lon):
    lat,lon=np.radians(lat),np.radians(lon)
    return 6371.0088*np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])

def assemble(t,ext):
    assert t.obs.is_unique and not t.y.isna().any() and t.y.min()>=0
    assert t.station_id.nunique()==len(ext)
    ext=ext.set_index('station_id')
    check=ext.loc[t.station_id]
    assert np.allclose(check[['lat','lon','depth']],t[['lat','lon','depth_used']],rtol=0,atol=1e-9)
    keys=['lat','lon','date','method','lo','hi']
    t=t.copy()
    ds=DisjointSet(range(len(t)))
    for a,b in cKDTree(xyz(t.lat,t.lon)).query_pairs(1.0):
        ds.merge(a,b)
    for members in t.groupby(['doi','id']).indices.values():
        for j in members[1:]:
            ds.merge(int(members[0]),int(j))
    t['block']=['B%04d'%(v+1) for v in pd.factorize(np.array([ds[j] for j in range(len(t))]))[0]]
    g=t.groupby(keys,sort=False,dropna=False)
    assert g[['sea','hab','env','mat','type','block','doi','paper']].nunique(dropna=False).max().max()==1
    t['group_id']=g.obs.transform('first')
    s=g.agg(group_id=('obs','first'),site_block=('block','first'),records=('obs','size'),observation_ids=('obs','|'.join),
            sea=('sea','first'),habitat=('hab','first'),environment=('env','first'),material=('mat','first'),record_type=('type','first'),
            source=('doi','first'),paper=('paper','first'),etopo=('etopo','mean'),y=('y','mean')).reset_index()
    m=t[['station_id','group_id']].join(ext.drop(columns=['input_row','lat','lon']),on='station_id',validate='many_to_one')
    w=m.drop(columns='station_id').groupby('group_id').mean()
    s=s.join(w,on='group_id',validate='one_to_one').copy()
    assert s.records.sum()==len(t) and s.group_id.is_unique
    s['partition']='Development'
    _,hold=next(GroupShuffleSplit(n_splits=1,test_size=.2,random_state=42).split(s,groups=s.site_block))
    s.loc[hold,'partition']='Holdout'
    assert s.groupby('site_block').partition.nunique().max()==1
    return s

def split(s,seed):
    return GroupKFold(n_splits=5,shuffle=True,random_state=seed).split(s,groups=s.site_block)

if __name__=='__main__':
    d=assemble(pd.read_pickle('input.pkl'),pd.read_csv('env.csv'))
    print(d.groupby('partition').agg({'site_block':'nunique','group_id':'size','records':'sum'}))
    print(d.groupby('site_block').size().describe())
    d.to_pickle('assembled.pkl')
    d[d.partition=='Development'].reset_index(drop=True).to_pickle('dev.pkl')
