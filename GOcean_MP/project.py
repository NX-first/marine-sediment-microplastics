"""Global sediment MP scenarios from the fitted Sediment_MP model and a prepared ocean grid."""
import argparse, sys, json, zipfile, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.linalg import cho_solve, cho_factor
from types import SimpleNamespace
RADIUS=6371.0088
METHODS=['micro-FTIR','FTIR','ATR-FTIR']
SEED=927
B=200

def distance(t,q):
    return 2*RADIUS*np.arcsin(np.minimum(1.,cKDTree(t).query(q)[0]/(2*RADIUS)))

def as_scenario(q,method=METHODS[0]):
    return q.assign(method=method,sea='Unknown',habitat='Submerged seabed',environment='Seabed',
                    year=np.nan,lo=np.nan,hi=np.nan)

def prepare(model):
    sys.path.insert(0,str(model/'Reproduce'))
    import engine, cli
    with zipfile.ZipFile(model/'Sediment_MP.pyz') as z:
        assert (model/'Reproduce'/'engine.py').read_bytes()==z.read('engine.py')
        f=cli.load_model(z)
    events=pd.read_csv(model/'Data'/'Event_inputs.csv')
    groups=pd.read_csv(model/'Validation'/'groups.csv')
    joint=events.merge(groups[['group_id','site_block','partition','observed_items_kg']],on='group_id',validate='1:1')
    dev=joint[joint.partition.eq('Development')].reset_index(drop=True)
    test=joint[joint.partition.eq('Holdout')].reset_index(drop=True)
    t=f['training']
    assert len(dev)==1037 and len(test)==255
    x,_=engine.prep(dev,f['stats'])
    for k in t:
        if x[k].dtype.kind in 'US': assert np.array_equal(t[k],x[k])
        else: np.testing.assert_allclose(t[k],x[k],atol=1.e-8,rtol=0,equal_nan=True)
    return engine,f,dev,test

def ensemble(eng,f,dev):
    # Refit robust kernel coefficients with replacement at the site-block level.
    # Freeze preprocessing and hyperparameters at the deployed model settings.
    t=f['training']
    K=eng.kernel(t,t,f['weights'])
    y=np.log1p(dev.observed_items_kg.to_numpy())
    blocks,ids=pd.factorize(dev.site_block)
    assert len(ids)==904
    rng=np.random.default_rng(SEED)
    weights=np.zeros((len(dev),B))
    intercepts=np.zeros(B)
    for j in range(B):
        sample=rng.integers(len(ids),size=len(ids))
        freq=np.bincount(sample,minlength=len(ids))[blocks]
        ix=np.flatnonzero(freq)
        km=K[np.ix_(ix,ix)]
        intercepts[j]=mu=np.average(y,weights=freq)
        res=y[ix]-mu
        for _ in range(5):
            A=km.copy()
            A.flat[::len(km)+1]+=(1+(res/1.75)**2)/freq[ix]
            alpha=cho_solve(cho_factor(A,lower=True,check_finite=False),y[ix]-mu,check_finite=False)
            res=y[ix]-mu-km@alpha
        weights[ix,j]=alpha
        if j==0:
            # Check frequency weighting against an explicit duplicate-row refit.
            a=np.repeat(np.arange(len(dev)),freq)
            A0=K[np.ix_(a,a)]
            res0=y[a]-mu
            for _ in range(5):
                A=A0.copy()
                A.flat[::len(A0)+1]+=1+(res0/1.75)**2
                alpha0=cho_solve(cho_factor(A,lower=True),y[a]-mu)
                res0=y[a]-mu-A0@alpha0
            np.testing.assert_allclose(weights[:,0],np.bincount(a,weights=alpha0,minlength=len(dev)),atol=1e-9,rtol=0)
        if (j+1)%50==0: print('Bootstrap refits',j+1,flush=True)
    return weights,intercepts

def simulate(g,eng,f,dev):
    t=f['training']
    fit=dev.loc[eng.textkey(dev.method)=='micro-ftir']
    ix=fit.index.to_numpy()
    assert len(ix)==314
    # Environmental distance uses the fitted 18-variable transformation with missingness.
    env=t['z'][ix]
    cross=cdist(env,env)
    block=fit.site_block.to_numpy()
    cross[block[:,None]==block[None,:]]=np.inf
    q95=np.quantile(cross.min(axis=1),.95)
    depth_min,depth_max=fit.depth.min(),fit.depth.max()
    w,mu=ensemble(eng,f,dev)
    centre=eng.xyz(g.lat_degN,g.lon_degE)
    g['MP_distance_km']=np.where(g.R4_ocean.eq(1),distance(t['space'],centre),np.nan)
    g['MP_method_km']=np.where(g.R4_ocean.eq(1),distance(t['space'][ix],centre),np.nan)
    g['MP_near_obs']=np.where(g.R4_ocean.eq(1),g.MP_distance_km.le(500).astype(int),np.nan)
    g['MP_polar']=np.where(g.R4_ocean.eq(1),g.lat_degN.abs().ge(81).astype(int),np.nan)
    g['MP_valid']=(g.R4_ocean.eq(1)&g.N_env.ge(12)&g.lat.notna()).astype(int)
    g['MP_status']=np.select([g.R4_ocean.eq(0),g.lat.isna(),g.N_env.lt(12),g.MP_polar.eq(1),g.MP_near_obs.eq(0)],
        ['Outside R4','No wet pixel','Sparse grids','Polar extension','Distant'],'Near site')
    use=g[g.MP_valid.eq(1)].copy()
    use['depth']=use.mean_depth_m
    q=as_scenario(use)
    outputs=[]
    for start in range(0,len(q),384):
        b=q.iloc[start:start+384]
        v,_=eng.prep(b,f['stats'])
        A=eng.kernel(v,t,f['weights'])
        z=np.maximum(0,A@f['alpha']+f['center'])
        raw=np.expm1(z)
        trials=np.expm1(np.maximum(0,A@w+mu))
        low,mid,high=np.quantile(trials,[.025,.5,.975],axis=1)
        ed=cKDTree(env).query(v['z'])[0]
        eok=(ed<=q95)&b.depth.between(depth_min,depth_max).to_numpy()
        pred=dict(MP_rep_items_kg=raw,MP_log1p=z,MP_p50_items_kg=mid,
                  MP_p025_items_kg=low,MP_p975_items_kg=high,MP_env_dist=ed,
                  MP_env_match=eok.astype(int),MP_high_1000=(raw>=1000).astype(int))
        for m,key in zip(METHODS[1:],['MP_FTIR_items_kg','MP_ATR_items_kg']):
            pred[key]=np.expm1(eng.predict(f,b.assign(method=m)))
        outputs.append(pd.DataFrame(pred,index=b.index))
        if start%7680==0:print('Global predictions',start+len(b),'of',len(q),flush=True)
    g=g.join(pd.concat(outputs))
    assert np.allclose(np.log1p(g.MP_rep_items_kg),g.MP_log1p,equal_nan=True)
    assert (g.MP_p025_items_kg.dropna()<=g.MP_p50_items_kg.dropna()).all() and (g.MP_p50_items_kg.dropna()<=g.MP_p975_items_kg.dropna()).all()
    return g,dict(method_training_events=len(ix),environment_q95=float(q95),depth_min=float(depth_min),depth_max=float(depth_max))

def evaluate(g,eng,f,test):
    t=test.loc[eng.textkey(test.method)=='micro-ftir'].copy()
    t['grid_id']=((np.floor(t.lat)+90)*360+np.floor(t.lon)+180).astype(int)
    t['standardized_site']=np.expm1(eng.predict(f,as_scenario(t)))
    t=t.merge(g[['grid_id','MP_valid','MP_status','MP_rep_items_kg']],on='grid_id',how='left',validate='m:1')
    def stats(y,p):
        a,b=np.log1p(y),np.log1p(p)
        return dict(n=int(len(y)),log_r2=float(1-np.sum((a-b)**2)/np.sum((a-a.mean())**2)),
             mae=float(np.mean(np.abs(y-p))),median_ae=float(np.median(np.abs(y-p))),
             spearman=float(pd.Series(y).rank().corr(pd.Series(p).rank())))
    cell=t.loc[t.MP_valid==1].groupby('grid_id').agg(obs=('observed_items_kg','mean'),pred=('MP_rep_items_kg','first'))
    scores=dict(standardized_sites=stats(t.observed_items_kg,t.standardized_site),
                matched_events=int(t.MP_valid.eq(1).sum()),matched_grid=stats(cell.obs,cell.pred))
    return scores,t[['group_id','grid_id','observed_items_kg','standardized_site','MP_valid','MP_status','MP_rep_items_kg']]

def run():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('grid',type=Path)
    parser.add_argument('model',type=Path)
    parser.add_argument('output',type=Path)
    cfg=parser.parse_args()
    if cfg.output.exists():parser.error('Choose a new output folder.')
    eng,f,dev,test=prepare(cfg.model)
    g=pd.read_csv(cfg.grid)
    assert g.grid_id.is_unique and len(g)==46077 and g.R4_ocean.sum()==45949
    g,diag=simulate(g,eng,f,dev)
    scores,trans=evaluate(g,eng,f,test)
    mask=g.MP_valid.eq(1)
    diag.update(scores)
    diag.update(replicates=B,seed=SEED,n_reference=len(g),n_ocean=int(g.R4_ocean.sum()),n_valid=int(mask.sum()),
        n_near=int((mask&g.MP_near_obs.eq(1)).sum()),n_polar=int((mask&g.MP_polar.eq(1)).sum()),
        n_method_near=int((mask&g.MP_method_km.le(500)).sum()),n_env_match=int(g.MP_env_match.sum()),
        total_ocean_km2=g.loc[g.R4_ocean.eq(1),'ocean_area_m2'].sum()/1.e6,
        covered_km2=g.loc[mask,'ocean_area_m2'].sum()/1.e6,
        area_weighted_mean=np.average(g.loc[mask,'MP_rep_items_kg'],weights=g.loc[mask,'ocean_area_m2']),
        model_sha256=hashlib.sha256((cfg.model/'Sediment_MP.pyz').read_bytes()).hexdigest())
    order=list(g.columns[:10])+['MP_status','MP_rep_items_kg','MP_valid','MP_distance_km','MP_near_obs','MP_p50_items_kg',
           'MP_p025_items_kg','MP_p975_items_kg','MP_log1p','MP_high_1000','MP_method_km','MP_env_dist',
           'MP_env_match','N_env','MP_polar','R4_ocean','MP_FTIR_items_kg','MP_ATR_items_kg','lon','lat']
    export=g[order].rename(columns={'lon':'input_lon','lat':'input_lat'})
    cfg.output.mkdir(parents=True)
    export.to_csv(cfg.output/'GOcean_MP_Abundance.csv',index=False)
    (cfg.output/'summary.json').write_text(json.dumps(diag,indent=2,allow_nan=False))
    trans.to_csv(cfg.output/'transfer_check.csv',index=False)
    print(json.dumps(diag,indent=2))
    print(g.groupby('MP_status').MP_rep_items_kg.agg(['size','count','min','median','max']))
if __name__=='__main__': run()
