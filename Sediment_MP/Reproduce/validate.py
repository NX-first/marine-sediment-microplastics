"""Lock the development model, perform repeated grouped CV and score held-out sites."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from sklearn.metrics import r2_score,mean_absolute_error,root_mean_squared_error,confusion_matrix,f1_score,precision_score,recall_score
from dataset import split
from engine import FIELDS,THRESHOLD,fit,predict,support

def metric(y,z):
    pred=np.expm1(z)
    p=pred>=THRESHOLD
    t=y>=THRESHOLD
    tn,fp,fn,tp=confusion_matrix(t,p,labels=[False,True]).ravel()
    return dict(log_r2=r2_score(np.log1p(y),z),raw_r2=r2_score(y,pred),mae=mean_absolute_error(y,pred),
        rmse=root_mean_squared_error(y,pred),macro_f1=f1_score(t,p,average='macro',zero_division=0),
        accuracy=np.mean(p==t),precision_high=precision_score(t,p,zero_division=0),recall_high=recall_score(t,p,zero_division=0),
        tn=tn,fp=fp,fn=fn,tp=tp)

def save(model,path):
    # Only arrays and JSON are used. All objects can be read with allow_pickle=False.
    np.savez_compressed(path,**model['training'],alpha=model['alpha'],center=model['center'],
        scaling=np.array(model['stats']),weights=json.dumps(model['weights']))

def score(d,z,folds,i):
    m=dict(evaluation=d.partition.iloc[0],round=i,groups=len(d),records=d.records.sum(),**metric(d.y.to_numpy(),z))
    v=pd.DataFrame(dict(evaluation=m['evaluation'],round=i,fold=folds,group_id=d.group_id,site_block=d.site_block,
        records=d.records,observed_items_kg=d.y,predicted_items_kg=np.expm1(z),observed_log=np.log1p(d.y),predicted_log=z))
    assert v.groupby('site_block').fold.nunique().max()==1
    print(m['evaluation'],i,'log R2 %.5f raw R2 %.5f F1 %.5f'%(m['log_r2'],m['raw_r2'],m['macro_f1']),flush=True)
    return m,v

def validate(all_data,weights,dest):
    dev=all_data.query("partition == 'Development'").reset_index(drop=True)
    test=all_data.query("partition == 'Holdout'").reset_index(drop=True)
    assert set(dev.site_block).isdisjoint(test.site_block)
    outcome=np.log1p(dev.y.to_numpy())
    mlist,points=[],[]
    zs=[]
    for i in range(1,21):
        z=np.full(len(dev),np.nan)
        folds=np.zeros(len(dev),int)
        for j,(a,b) in enumerate(split(dev,4300+i),start=1):
            assert not set(dev.site_block.iloc[a])&set(dev.site_block.iloc[b])
            assert np.all(folds[b]==0)
            model=fit(dev.iloc[a][FIELDS],outcome[a],weights)
            z[b]=predict(model,dev.iloc[b][FIELDS])
            folds[b]=j
        assert np.isfinite(z).all() and np.all(folds>0)
        m,v=score(dev,z,folds,i)
        mlist.append(m)
        points.append(v)
        zs.append(z)
    dev['predicted_items_kg']=np.expm1(np.mean(zs,axis=0))
    final=fit(dev[FIELDS],outcome,weights)
    pred=predict(final,test[FIELDS])
    m,v=score(test,pred,0,0)
    mlist.append(m)
    points.append(v)
    test['predicted_items_kg']=np.expm1(pred)
    metrics=pd.DataFrame(mlist)
    print('Mean development scores',metrics.iloc[:20].mean(numeric_only=True).to_dict())
    print('Holdout scores',m)
    if not metrics.log_r2.gt(.70).all():
        raise RuntimeError('One or more primary scores do not exceed 0.70. No model exported.')
    dest=Path(dest)
    dest.mkdir(exist_ok=False,parents=True)
    metrics.to_csv(dest/'metrics.csv',index=False)
    pd.concat(points,ignore_index=True).to_csv(dest/'validation.csv',index=False)
    g=pd.concat([dev,test],ignore_index=True).rename(columns={'lat':'latitude','lon':'longitude','y':'observed_items_kg'})
    g[['group_id','site_block','partition','latitude','longitude','date','method','environment','records','observation_ids',
        'observed_items_kg','predicted_items_kg']].to_csv(dest/'groups.csv',index=False)
    all_data[['group_id',*FIELDS]].to_csv(dest/'event_inputs.csv',index=False)
    test[['group_id',*FIELDS]].to_csv(dest/'holdout_inputs.csv',index=False)
    save(final,dest/'fitted.npz')

if __name__=='__main__':
    import sys
    with open('weights.json',encoding='utf-8') as f:
        w=json.load(f)
    validate(pd.read_pickle('assembled.pkl'),w,sys.argv[1])
