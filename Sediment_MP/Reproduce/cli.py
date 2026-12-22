"""Estimate mean microplastic abundance in marine sediment, in items per dry kilogram."""
import argparse, io, gzip, os, subprocess, sys, tempfile, zipfile
from pathlib import Path
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
import pandas as pd
import json
from engine import GRID, CATS, FIELDS, THRESHOLD, predict, support

SHORT=['group_id','lat','lon','depth','date','method','sea','habitat','environment','lo','hi']
def load_model(z):
    with np.load(io.BytesIO(z.read('fitted.npz')),allow_pickle=False) as a:
        return dict(training={key:a[key] for key in a.files if key not in ['scaling','weights','center','alpha']},
                    stats=a['scaling'],weights=json.loads(str(a['weights'])),center=float(a['center']),alpha=a['alpha'])

def numeric(df,names):
    for k in names:
        raw=df[k].astype('string').str.strip().replace('',pd.NA)
        x=pd.to_numeric(raw,errors='coerce').astype(float)
        bad=raw.notna()&~np.isfinite(x)
        if bad.any():
            raise ValueError(f'Invalid number in {k} at row {int(bad.idxmax())+2}.')
        df[k]=x

def read_table(path,short):
    x=pd.read_csv(path,dtype=str,encoding='utf-8-sig',keep_default_na=False)
    x.columns=x.columns.str.strip()
    if x.empty or x.columns.duplicated().any():
        raise ValueError('Use unique headers and at least one input row.')
    if 'group_id' not in x:
        x['group_id']=x['station_id'] if 'station_id' in x else [f'G{i+1:05d}' for i in range(len(x))]
    required=['lat','lon','depth']+CATS+([] if short else GRID)
    missing=[k for k in required if k not in x]
    if missing:
        raise ValueError('Missing fields: '+', '.join(missing))
    for c in ['year','date','lo','hi']:
        if c not in x:
            x[c]=''
    for c in ['group_id']+CATS:
        x[c]=x[c].str.strip()
        if x[c].eq('').any():
            raise ValueError('Blank '+c+'. Use an explicit name or Unknown for an unavailable context label.')
    if x.group_id.duplicated().any():
        raise ValueError('Supply a unique group_id for each event.')
    numeric(x,['lat','lon','depth','lo','hi']+([] if short else ['year',*GRID]))
    invalid=~(x.lat.abs().lt(81)&x.lon.between(-180,180)&x.depth.gt(0))
    if invalid.any():
        raise ValueError(f'Check latitude (-81,81), longitude [-180,180] and positive depth at row {int(invalid.idxmax())+2}.')
    if (x.lo.lt(0)|x.hi.le(0)|x.lo.ge(x.hi)).any():
        raise ValueError('Invalid particle size limits. Enter micrometres or leave blank.')
    if not short:
        bad=x.year.notna()&(~x.year.between(1,9999)|x.year.mod(1).ne(0))
        if bad.any():
            raise ValueError('Use an integer year or a blank.')
    return x

def extract(x,path):
    src=path if path is not None else Path(sys.argv[0]).resolve().parents[2]/'Environmental_variables'/'Station_extraction'
    code=src/'extract.py'
    if not code.is_file():
        raise FileNotFoundError('Supply the Station_extraction directory with --extractor.')
    py=Path(os.environ.get('LOCALAPPDATA',''))/'MarineStation285'/'venv'/'Scripts'/'python.exe'
    with tempfile.TemporaryDirectory() as tmp:
        station,env=Path(tmp)/'stations.csv',Path(tmp)/'environment.csv'
        x[['group_id','lat','lon','date','depth']].rename(columns={'group_id':'station_id'}).to_csv(station,index=False)
        subprocess.run([str(py) if py.is_file() else sys.executable,'-X','utf8','-B',str(code),str(station),str(env)],check=True)
        e=pd.read_csv(env,dtype={'station_id':str},keep_default_na=False)
        if e.station_id.tolist()!=x.group_id.tolist() or not np.allclose(e[['lat','lon','depth']],x[['lat','lon','depth']],atol=1e-8,rtol=0):
            raise ValueError('Extracted rows do not match station input.')
        x[['year',*GRID]]=e[['year',*GRID]]
        numeric(x,['year',*GRID])
    return x

def infer(f,x):
    batches=[]
    if x[GRID].isna().all(axis=1).any():
        raise ValueError('At least one environmental grid value is needed per row.')
    for i in range(0,len(x),192):
        q=x.iloc[i:i+192].reset_index(drop=True)
        z=predict(f,q)
        if not np.isfinite(z).all():
            raise ValueError('Non-finite estimate. Check inputs.')
        raw=np.expm1(z)
        k=support(f,q)
        status=np.select([k.same_method_groups.eq(0),k.grid_values_present.lt(12),k.same_method_region_groups.eq(0),
                          k.same_method_region_groups.lt(5)],['Unseen method','Sparse grids','Unseen method-region pair',
                                                              'Limited local context'],default='Represented method-region pair')
        batches.append(pd.concat([pd.DataFrame(dict(group_id=q.group_id,predicted_items_kg=raw,
                    predicted_log=z,high_1000=(raw>=THRESHOLD).astype(int),support=status)),k],axis=1))
    return pd.concat(batches,ignore_index=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path,nargs='?',help='UTF-8 CSV of event inputs')
    p.add_argument('output',type=Path,nargs='?',help='New prediction CSV')
    g=p.add_mutually_exclusive_group()
    g.add_argument('--template',type=Path,help='Write a full prediction template')
    g.add_argument('--station-template',type=Path,help='Write a short station template')
    g.add_argument('--validation',type=Path,help='Export held-out and out-of-fold predictions')
    g.add_argument('--stations',action='store_true',help='Extract grids for short station input first')
    p.add_argument('--extractor',type=Path,help='Directory containing the supplied extract.py, used with --stations')
    opt=p.parse_args()
    try:
        with zipfile.ZipFile(sys.argv[0]) as archive:
            dest=opt.validation or opt.template or opt.station_template
            if opt.extractor and not opt.stations:
                p.error('--extractor requires --stations')
            if dest:
                if opt.input or opt.output:
                    p.error('Use export options on their own.')
                if opt.validation:
                    with dest.open('xb') as f:
                        f.write(gzip.decompress(archive.read('validation.csv.gz')))
                else:
                    pd.DataFrame(columns=SHORT if opt.station_template else ['group_id',*FIELDS]).to_csv(dest,mode='x',index=False,encoding='utf-8-sig')
            else:
                if not opt.input or not opt.output:
                    p.error('Provide input.csv and output.csv or use an export option.')
                dest=opt.output
                if dest.exists():
                    raise FileExistsError('The output file already exists. Choose a new name.')
                x=read_table(opt.input,opt.stations)
                if opt.stations:
                    x=extract(x,opt.extractor)
                result=infer(load_model(archive),x)
                result.to_csv(dest,encoding='utf-8-sig',index=False,mode='x')
                print(f'Predicted {len(x)} event(s). Check the support column before interpretation.')
            print('Saved',dest)
    except (ValueError,OSError,KeyError,subprocess.CalledProcessError) as err:
        p.exit(1,f'Error: {err}\n')

if __name__=='__main__':
    main()
