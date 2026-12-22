"""Development-only kernel weight selection via penalized grouped CV error."""
from engine import *
from dataset import split
from scipy.optimize import minimize
import json

def slice_values(vals,idx):
    return {k:v[idx] for k,v in vals.items()}

def tune(d):
    y=np.log1p(d.y.to_numpy())
    keys=list(PRIOR)
    w0=np.log(list(PRIOR.values()))
    def ready():
        for seed in [1776,2025]:
            for a,b in split(d,seed):
                t,stats=prep(d.iloc[a])
                q,_=prep(d.iloc[b],stats)
                m={k:np.concatenate([v,q[k]]) for k,v in t.items()}
                vals=np.empty((len(keys),len(y),len(a)),dtype=np.float32)
                for i,(key,K) in enumerate(terms(m,t)):
                    assert keys[i]==key
                    vals[i]=K
                yield vals.reshape(len(keys),-1),a,b
    parts=list(ready())
    print('Cached kernels',flush=True)
    def obj(wlog):
        w=np.exp(wlog)
        g=np.zeros(len(w))
        obj=0
        for M,a,b in parts:
            K=(w.astype('float32')@M).astype('float64').reshape(len(y),len(a))
            A=K[:len(a)]
            B=K[len(a):]
            A.flat[::len(A)+1]+=1.
            cf=cho_factor(A,lower=True)
            mu=y[a].mean()
            alpha=cho_solve(cf,y[a]-mu)
            err=B@alpha+mu-y[b]
            obj+=err@err/2
            r=np.concatenate([-cho_solve(cf,B.T@err),err])
            g+=w*(M@np.outer(r,alpha).astype('float32').ravel())
        print('OOF log R2 %.5f; weight penalty %.2f'%(1-obj/np.sum((y-y.mean())**2),1.5*np.sum((wlog-w0)**2)),flush=True)
        return obj+1.5*np.sum((wlog-w0)**2),g+3*(wlog-w0)
    sol=minimize(obj,w0,jac=True,method='L-BFGS-B',bounds=[(-5.,3.)]*len(keys),options=dict(maxiter=30,ftol=1.e-6))
    return dict(zip(keys,np.exp(sol.x).round(5).tolist()))

if __name__=='__main__':
    d=pd.read_pickle('dev.pkl')
    assert d.partition.eq('Development').all()
    w=tune(d)
    print(w)
    with open('weights.json','w') as f:
        json.dump(w,f,indent=2)
