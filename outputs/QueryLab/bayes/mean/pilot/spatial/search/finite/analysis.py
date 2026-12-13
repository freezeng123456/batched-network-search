from pathlib import Path
import numpy as np
from scipy.special import ndtri
import json
root=Path(__file__).resolve().parent/'records'
names=['One','Two','Three','Hidden','Exceed']
def stats(d):
    mean=d.mean(axis=1).mean()
    radius=ndtri(.995)*np.sqrt(np.sum(d.var(axis=1,ddof=1)/d.shape[1]))/len(d)
    return [mean,mean-radius,mean+radius]
def main():
    results={}
    data=[]
    for k in [256,4096]:
        x=np.load(root/('k%d.npz'%k))['scores']
        gap=x[:,0:1]-x[:,1:]
        assert np.all(gap>=0) and gap.shape==(16384,5)
        data.append(gap)
        info={}
        results[k]=info
        for j,label in enumerate(names):
            m=gap[:,j]
            diff=gap[:,2]-m
            info[label]=dict(mean=m.mean(),rms=np.sqrt((m*m).mean()),hit=(m==0).mean(),
                             paired=stats(diff[None,:]),scaled=ndtri(1-1/k)*diff.mean())
    arr=np.stack(data)
    results['paired']={n:stats(arr[:,:,2]-arr[:,:,j]) for j,n in enumerate(names)}
    results['primary_pass']=bool(results['paired']['Two'][2]<0)
    results['secondary_pass']=bool(results['primary_pass'] and results['paired']['Hidden'][2]<0)
    print(json.dumps(results,indent=2))
if __name__=='__main__':
    main()
