"""Verify a fresh projection against the distributed grid and reconstruct regional summaries."""
from pathlib import Path
import argparse,json,sys
import numpy as np
import pandas as pd

def summary(g):
    a=g.loc[g.R4_ocean.eq(1)]
    rows=[]
    for key,t in [('Global',a),*list(a.groupby('region'))]:
        q=t.loc[t.MP_valid==1]
        w=q.ocean_area_m2
        supported=q.MP_env_match.eq(1)&q.MP_method_km.le(500)&q.MP_polar.eq(0)
        rows.append(dict(region=key,r4_cells=len(t),predicted_cells=len(q),
            wet_km2=t.ocean_area_m2.sum()/1.e6,predicted_km2=w.sum()/1.e6,
            predicted_fraction=w.sum()/t.ocean_area_m2.sum(),area_near_fraction=w[q.MP_near_obs==1].sum()/w.sum(),
            area_near_method_fraction=w[q.MP_method_km<=500].sum()/w.sum(),similar_nearby_nonpolar_cells=int(supported.sum()),
            weighted_micro_FTIR_items_kg=np.average(q.MP_rep_items_kg,weights=w),
            weighted_FTIR_items_kg=np.average(q.MP_FTIR_items_kg,weights=w),
            weighted_ATR_FTIR_items_kg=np.average(q.MP_ATR_items_kg,weights=w)))
    return pd.DataFrame(rows)

def check(g,info):
    assert len(g)==info['n_reference']==46077 and g.grid_id.is_unique
    assert g.R4_ocean.sum()==info['n_ocean']==45949
    ok=g.MP_valid.eq(1)
    assert ok.sum()==info['n_valid']==44212
    assert (g.grid_id==360*(g.lat_s+90)+g.lon_w+180).all()
    assert ok.equals((g.N_env>=12)&g.R4_ocean.eq(1)&g.input_lon.notna()&g.input_lat.notna())
    assert ((g.loc[ok,'input_lon']>=g.loc[ok,'lon_w'])&(g.loc[ok,'input_lon']<g.loc[ok,'lon_e'])).all()
    assert ((g.loc[ok,'input_lat']>=g.loc[ok,'lat_s'])&(g.loc[ok,'input_lat']<g.loc[ok,'lat_n'])).all()
    for f in ['MP_rep_items_kg','MP_log1p','MP_high_1000','MP_env_match','MP_env_dist','MP_FTIR_items_kg',
              'MP_ATR_items_kg','MP_p025_items_kg','MP_p50_items_kg','MP_p975_items_kg']:
        assert g[f].notna().equals(ok)
        assert g.loc[ok,f].ge(0).all()
    v=g.loc[ok]
    assert v.MP_p025_items_kg.le(v.MP_p50_items_kg).all() and v.MP_p50_items_kg.le(v.MP_p975_items_kg).all()
    np.testing.assert_allclose(np.log1p(v.MP_rep_items_kg),v.MP_log1p,rtol=0,atol=1.e-11)
    assert (v.MP_near_obs==v.MP_distance_km.le(500)).all()
    assert (v.MP_high_1000==v.MP_rep_items_kg.ge(1000)).all()
    assert (v.MP_env_match==(v.MP_env_dist.le(info['environment_q95'])&v.mean_depth_m.between(info['depth_min'],info['depth_max']))).all()
    assert (v.MP_polar==v.lat_degN.abs().ge(81)).all()
    assert ((v.MP_method_km+1e-8)>=v.MP_distance_km).all()
    assert (v.MP_polar==1).sum()==info['n_polar']==2806

def verify(actual,expected):
    g=pd.read_csv(actual/'GOcean_MP_Abundance.csv')
    info=json.loads((actual/'summary.json').read_text())
    check(g,info)
    ref=pd.read_csv(expected/'GOcean_MP_Abundance.csv')
    pd.testing.assert_frame_equal(g,ref[g.columns],check_exact=False,check_dtype=False,rtol=1.e-9,atol=1.e-8)
    test=pd.read_csv(actual/'transfer_check.csv')
    pd.testing.assert_frame_equal(test,pd.read_csv(expected/'transfer_check.csv'),check_exact=False,rtol=1.e-9,atol=1.e-8)
    s=test[test.MP_valid==1].groupby('grid_id').agg(y=('observed_items_kg','mean'),p=('MP_rep_items_kg','first'))
    a,b=np.log1p(s.y),np.log1p(s.p)
    log_r2=1-((a-b)**2).sum()/((a-a.mean())**2).sum()
    assert len(s)==58 and abs(log_r2-info['matched_grid']['log_r2'])<1.e-10
    print('Verified all rows, predictions, coverage masks, percentiles and matched holdout cells.')
    return summary(g)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('actual',type=Path)
    parser.add_argument('reference',type=Path,nargs='?',default=Path(__file__).resolve().parent/'results')
    parser.add_argument('--regions',type=Path)
    opts=parser.parse_args()
    v=verify(opts.actual,opts.reference)
    if opts.regions:v.to_csv(opts.regions,index=False,mode='x')
    print(v.round(5).to_string(index=False))
