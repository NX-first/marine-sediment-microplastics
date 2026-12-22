"""Spatial kernel ridge regression for log1p station-event mean abundance."""
import numpy as np
import pandas as pd
from scipy.linalg import cho_solve,cho_factor
from scipy.spatial.distance import cdist

GRID=['TOC','Salinity','Bottom DO','Bottom temperature','Bottom Drag',
      'Bottom water velocity','x_seafloor_organic_carbon','x_sediment_grain_size',
      'x_sediment_porosity','x_slope','x_coastdist','x_bottom_no3','x_npp',
      'x_tide_m2','wind','wave_height','x_chla','major_watercourse_km']
CATS=['method','sea','habitat','environment']
FIELDS=['lat','lon','depth','year','lo','hi']+CATS+GRID
THRESHOLD=1000.0
PRIOR=dict(method=.85, region=.35, habitat=.40, environment=.15, family=.40, size=.12,
           geo=.15, depth=.15, grids=.26, method_region=1.6, method_habitat=.4,
           method_region_habitat=1.2, local=.85, broad=.35, local_depth=.25,
           method_grids=.25, time=.20, regional_grids=.12, local_grids=.15)

def xyz(lat,lon):
    lat,lon=np.radians(lat),np.radians(lon)
    return 6371.0088*np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])

def textkey(s):
    return (s.fillna('').astype(str).str.strip().str.casefold().str.replace('\u03bc','micro',regex=False)
            .str.replace(r'\s+',' ',regex=True).to_numpy(dtype=str))

def prep(x,stats=None):
    v=x[GRID].to_numpy(dtype=float)
    if stats is None:
        q=np.nanpercentile(v,[25,50,75],axis=0)
        stats=(q[1],np.where(q[2]>q[0],q[2]-q[0],1.0))
    val=np.arcsinh((v-stats[0])/stats[1])
    z=np.column_stack([np.nan_to_num(val).clip(-4,4),np.isnan(v)])/np.sqrt(len(GRID))
    size=np.log1p(x[['lo','hi']].to_numpy(dtype=float))
    yr=x['year'].to_numpy(dtype=float)
    a={c:textkey(x[c]) for c in CATS}
    fam=pd.Series(a['method']).str.replace(r'^(rov|hov|gc) \(.*\)$',r'\1',regex=True)
    a.update(family=fam.to_numpy(dtype=str),space=xyz(x.lat,x.lon),z=z,dep=np.log1p(x.depth.to_numpy(float)),
             limits=np.column_stack([np.nan_to_num(size),np.isnan(size)]),year=yr)
    return a,stats

def terms(q,t):
    def eq(k):
        return ((q[k][:,None]==t[k][None,:]) & (q[k][:,None]!='')).astype(float)
    m,r,h=eq('method'),eq('sea'),eq('habitat')
    km=cdist(q['space'],t['space'])
    dp=np.exp(-np.abs(q['dep'][:,None]-t['dep'][None,:]))
    es=np.exp(-cdist(q['z'],t['z']))
    tm=np.exp(-np.abs(q['year'][:,None]-t['year'][None,:])/3)
    yield 'method',m
    yield 'region',r
    yield 'habitat',h
    yield 'environment',eq('environment')
    yield 'family',eq('family')
    yield 'size',np.exp(-cdist(q['limits'],t['limits']))
    yield 'geo',np.exp(-km/300)
    yield 'depth',dp
    yield 'grids',es
    yield 'method_region',m*r
    yield 'method_habitat',m*h
    yield 'method_region_habitat',m*r*h
    yield 'local',m*np.exp(-km/90)
    yield 'broad',m*np.exp(-km/750)
    yield 'local_depth',m*dp*np.exp(-km/250)
    yield 'method_grids',m*es
    yield 'time',m*np.nan_to_num(tm)
    yield 'regional_grids',r*es
    yield 'local_grids',es*np.exp(-km/120)

def kernel(q,t,weights):
    out=np.zeros((len(q['method']),len(t['method'])))
    for name,K in terms(q,t):
        out+=weights[name]*K
    return out

def fit(x,y,weights):
    t,stats=prep(x)
    K=kernel(t,t,weights)
    # Five Cauchy reweighting steps. Every training group retains positive weight.
    center=np.mean(y)
    residual=y-center
    for _ in range(5):
        A=K.copy()
        A.flat[::len(K)+1]+=1.+(residual/1.75)**2
        alpha=cho_solve(cho_factor(A,lower=True),y-center)
        residual=y-center-K@alpha
    return dict(training=t,stats=stats,weights=weights,alpha=alpha,center=center)

def predict(model,x):
    q,_=prep(x,model['stats'])
    t=model['training']
    z=model['center']+kernel(q,t,model['weights'])@model['alpha']
    return z.clip(min=0.)

def support(model,x):
    q,_=prep(x,model['stats'])
    t=model['training']
    km=cdist(q['space'],t['space'])
    m=q['method'][:,None]==t['method'][None,:]
    r=q['sea'][:,None]==t['sea'][None,:]
    k=np.where(m,km,np.inf).min(axis=1)
    return pd.DataFrame({'grid_values_present':x[GRID].notna().sum(axis=1).to_numpy(),
        'same_method_groups':m.sum(axis=1),'same_method_region_groups':(m&r).sum(axis=1),
        'nearest_same_method_km':np.where(np.isfinite(k),2*6371.0088*np.arcsin(np.minimum(k,12742.0176)/12742.0176),np.nan)})
