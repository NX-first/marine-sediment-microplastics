"""Read the source grid, verify R4 IDs and extract predictors for the sediment model."""
import sys, argparse
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
import rasterio as rio

def reference(book,inputs):
    wb=openpyxl.load_workbook(book,read_only=True,data_only=True)
    rows=wb.worksheets[0].iter_rows(max_col=10,values_only=True)
    cols=next(rows)
    grid=pd.DataFrame(rows,columns=cols)
    wb.close()
    ids=np.load(inputs/'annual_members.npz',allow_pickle=False)['grid_id']
    assert grid.grid_id.is_unique and len(grid)==46077 and len(ids)==45949
    assert (grid.grid_id==((grid.lat_s+90)*360+grid.lon_w+180)).all()
    assert np.allclose(grid.lat_s+.5,grid.lat_degN) and np.allclose(grid.lon_w+.5,grid.lon_degE)
    assert (grid.ocean_area_m2>0).all() and (grid.mean_depth_m>0).all()
    grid['R4_ocean']=grid.grid_id.isin(ids).astype(int)
    assert np.array_equal(np.sort(ids),np.sort(grid.loc[grid.R4_ocean==1,'grid_id'].values))
    return grid

def water_points(g,src):
    # Ensure the extraction point is over a wet ETOPO minute pixel inside the reference cell.
    # A centre on pixel edges uses the containing pixel to the south and east.
    q=g.copy()
    q['lat']=q.lat_degN.copy()
    q['lon']=q.lon_degE.copy()
    q['point_type']='Centre'
    with rio.open(src/'shelf'/'etopo_complete.tif') as s:
        assert s.shape==(10800,21600) and s.transform.almost_equals(rio.Affine(1/60,0,-180,0,-1/60,90),1.e-9)
        for deg,ix in g.groupby('lat_n').groups.items():
            r=(90-int(deg))*60
            data=s.read(1,window=((r,r+60),(0,21600)))
            wet=(data<0)&(data>-20000)
            col=((g.loc[ix,'lon_w'].to_numpy()+180)*60).astype(int)
            central=wet[30,col+30]
            for i,j in zip(ix[~central],col[~central]):
                y,x=np.nonzero(wet[:,j:j+60])
                if not len(y):
                    q.loc[i,['lat','lon']]=np.nan
                    q.loc[i,'point_type']='No wet pixel'
                    continue
                dist=(y-29.5)**2+((x-29.5)*np.cos(np.deg2rad(deg-.5)))**2
                z=dist.argmin()
                q.at[i,'lat']=deg-(y[z]+.5)/60
                q.at[i,'lon']=-180+(j+x[z]+.5)/60
                q.at[i,'point_type']='Wet subcell'
    return q

def polar_extras(xy,grids,names):
    # Same nearest-centre rule as extra_grids, with a polar-safe spherical search.
    from scipy.spatial import cKDTree
    from shelf import _xyz
    y=xy.C.to_numpy()
    x=xy.D.to_numpy()
    r=np.floor((90-y)*6+1.e-9).astype(int)
    c=np.floor((180+x)*6+1.e-9).astype(int)%2160
    out={}
    for k,name in names.items():
        with rio.open(grids/(name+'_10arcmin.tif')) as s:
            val=s.read(1,masked=True).astype(float).filled(np.nan)
        v=val[r,c]
        for sign in [1,-1]:
            skip=~np.isfinite(v)&(np.sign(y)==sign)
            if not skip.any():continue
            yy,xx=np.nonzero(np.isfinite(val)&((90-(np.arange(1080)[:,None]+.5)/6)*sign>80.5))
            if not len(yy):continue
            tree=cKDTree(_xyz(90-(yy+.5)/6,(xx+.5)/6-180))
            ds,idx=tree.query(_xyz(y[skip],x[skip]))
            v[skip]=np.where(ds<=2*np.sin(12.5/6371.0088),val[yy[idx],xx[idx]],np.nan)
        out[k]=v
    return pd.DataFrame(out,index=xy.index)

EXTRA=dict(x_bottom_no3='biooracle_v3_bottom_no3_mean_2010',x_slope='clim_etopo2022_seafloor_slope_static',
           x_coastdist='clim_gshhg_signed_coast_distance_static',x_tide_m2='clim_hamtide11a_m2_tide_amplitude_m2_static',
           x_chla='legacy_chlorophyll_a',x_npp='legacy_net_primary_production',x_sediment_grain_size='legacy_sediment_mean_grain_size',
           x_sediment_porosity='legacy_sediment_porosity',x_seafloor_organic_carbon='medusa_seafloor_organic_c_flux_avg_2006_2015')

def variables(p,folder):
    import raster_fields as rf, shelf
    from engine import GRID
    xy=p[['lat','lon']].rename(columns={'lat':'C','lon':'D'}).reset_index(drop=True)
    print('Primary grids',len(xy),flush=True)
    raw=rf.main_grids(xy,folder/'primary')
    values=raw[GRID[:6]].copy()
    safe=xy.C.abs().lt(81)
    print('Ten-minute fields',safe.sum(),'polar extension',(~safe).sum(),flush=True)
    a=rf.extra_grids(xy.loc[safe],folder/'grids')[list(EXTRA)]
    b=polar_extras(xy.loc[~safe],folder/'grids',EXTRA)
    values=values.join(pd.concat([a,b]).sort_index())
    lat=xy.C.to_numpy()
    lon=xy.D.to_numpy()
    rows=np.clip(np.floor((90-lat)*6+1e-9).astype(int),0,1079)
    cols=np.floor((180+lon)*6+1e-9).astype(int)%2160
    print('Wave, wind and river data',flush=True)
    match=shelf._grid_matcher(rows,cols)
    for k in ['wind','wave_height']:
        values[k]=match(shelf._read_grid(folder/'grids'/(shelf.GRID[k]+'_10arcmin.tif')))
    values['major_watercourse_km']=shelf._rivers(folder/'shelf',lat,lon)['major_watercourse_km']
    values.index=p.index
    return values[GRID]

def main():
    par=argparse.ArgumentParser(description=__doc__)
    par.add_argument('reference',type=Path)
    par.add_argument('r4',type=Path)
    par.add_argument('extractor',type=Path)
    par.add_argument('model',type=Path)
    par.add_argument('out',type=Path)
    opt=par.parse_args()
    sys.path[:0]=[str(opt.model/'Reproduce'),str(opt.extractor)]
    from engine import GRID
    base=reference(opt.reference,opt.r4/'inputs')
    g=base.loc[base.R4_ocean.eq(1)]
    print('R4 grid',len(g),g.ocean_area_m2.sum()/1e12,flush=True)
    wet=water_points(g,opt.extractor/'sources')
    print(wet.groupby(['point_type',wet.lat_degN.abs().ge(81)]).size(),flush=True)
    p=wet.dropna(subset=['lat','lon'])
    v=variables(p,opt.extractor/'sources')
    wet=wet.join(v)
    wet['N_env']=wet[GRID].count(axis=1)
    print(wet.groupby(['point_type',wet.lat_degN.abs().ge(81)]).N_env.describe(),flush=True)
    print(pd.crosstab(wet.N_env,wet.lat_degN.abs().ge(81)))
    print('Available',v.count())
    base=base.join(wet[['lat','lon','point_type','N_env',*GRID]])
    base.to_csv(opt.out,index=False)
if __name__=='__main__':
    main()
