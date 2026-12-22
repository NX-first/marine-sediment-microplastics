"""Rebuild all scores and the exact predictor from the observation workbook and extracted grid data."""
import argparse
import hashlib
import json
import os
import sys
from pathlib import Path
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
import pandas as pd
from dataset import assemble
from prepare import stations,read_data
from validate import validate
from package_model import package

def run():
    code=Path(__file__).resolve().parent
    home=code.parent
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('destination',type=Path,help='New, non-existing output directory')
    p.add_argument('--workbook',type=Path,default=home.parents[1]/'data'/'Marine_Sediment_Microplastics.xlsx')
    p.add_argument('--grids',type=Path,default=home/'Data'/'Environment.csv')
    p.add_argument('--retune',action='store_true',help='Optionally re-estimate kernel weights on the development subset')
    opts=p.parse_args()
    if opts.destination.exists():
        p.error('Use a new output directory.')
    for path,key in [(opts.workbook,'workbook'),(opts.grids,'grids')]:
        digest=hashlib.sha256(path.read_bytes()).hexdigest()
        if digest!=json.loads((code/'input_hashes.json').read_text())[key]:
            raise ValueError('Source hash differs from the original '+key+'. Use the original inputs for exact reproduction.')
    observations=read_data(opts.workbook)
    t,u=stations(observations)
    s=assemble(t,pd.read_csv(opts.grids))
    weights=json.loads((code/'weights.json').read_text())
    if opts.retune:
        from tune import tune
        weights=tune(s.loc[s.partition.eq('Development')].reset_index(drop=True))
    validate(s,weights,opts.destination)
    package(opts.destination,opts.destination/'Sediment_MP.pyz')
    ref=pd.read_csv(home/'Validation'/'validation.csv')
    current=pd.read_csv(opts.destination/'validation.csv')
    assert ref[['group_id','site_block','round','fold']].equals(current[['group_id','site_block','round','fold']])
    if not opts.retune:
        np.testing.assert_allclose(ref.predicted_log,current.predicted_log,rtol=0,atol=1e-8)
        print('All splits and predictions verified.')
    else:
        print('Retuning finished. Maximum absolute deviation from archived log predictions:',
              np.abs(ref.predicted_log-current.predicted_log).max())

if __name__=='__main__':
    run()
