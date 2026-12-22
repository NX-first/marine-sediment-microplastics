"""Percentile intervals for a fixed fitted model, resampling entire holdout blocks."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

def bootstrap(validation,reps=5000,seed=9351):
    d=validation.loc[validation.evaluation=='Holdout'].reset_index(drop=True)
    ix,blocks=pd.factorize(d.site_block)
    rng=np.random.default_rng(seed)
    counts=np.vstack([np.bincount(rng.integers(0,len(blocks),size=len(blocks)),minlength=len(blocks)) for _ in range(reps)])
    w=np.vstack([np.ones(len(d)),counts[:,ix]])
    n=w.sum(axis=1)
    def r2(a,b):
        return 1-(w@((a-b)**2))/(w@(a**2)-(w@a)**2/n)
    y=d.observed_items_kg.to_numpy()
    p=d.predicted_items_kg.to_numpy()
    a,b=y>=1000,p>=1000
    tp=w@(a&b)
    tn=w@(~a&~b)
    fp=w@(~a&b)
    fn=w@(a&~b)
    data=dict(log_r2=r2(np.log1p(y),np.log1p(p)),raw_r2=r2(y,p),
           mae=w@np.abs(y-p)/n,rmse=np.sqrt(w@((y-p)**2)/n),
           macro_f1=tp/(2*tp+fp+fn)+tn/(2*tn+fp+fn),accuracy=(tp+tn)/n,
           precision_high=tp/(tp+fp),recall_high=tp/(tp+fn))
    return pd.DataFrame([dict(metric=k,estimate=t[0],lower_95=np.quantile(t[1:],.025),
                  upper_95=np.quantile(t[1:],.975),blocks=len(blocks),resamples=reps,seed=seed) for k,t in data.items()])

if __name__=='__main__':
    path=Path(__file__).resolve().parent.parent/'Validation'/'validation.csv'
    result=bootstrap(pd.read_csv(path))
    print(result.to_string(index=False))
    if len(sys.argv)>1:
        result.to_csv(sys.argv[1],index=False,mode='x')
