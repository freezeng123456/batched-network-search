from pathlib import Path
import numpy as np
from scipy.special import ndtri
from hashlib import sha256
import time
root=Path(__file__).resolve().parent/'records'
rows=64
replicates=16384

def top(array,number):
    idx=np.argpartition(-array,number-1,axis=1)[:,:number]
    return idx

def take(array,indices):
    return np.take_along_axis(array,indices,axis=1)

def paired(center,offset):
    return (center[:,:,None]*5+2+np.array([-offset,offset])).reshape(rows,-1)

def plan(k,readings):
    # Only observations at sites in the indicated batch enter each score.
    h=2*round(.736277783923*k/2)
    g=round(.667237391394*k)
    m=round(.213565185073*g)
    s=k-g-2*m
    assert 0<s<=2*m and (k-h)%2==0
    centers=np.broadcast_to(5*np.arange(k)+2,(rows,k))
    yield centers
    yc=readings[:,:h,1]
    both=top(yc,(k-h)//2)
    yield np.hstack((centers[:,:h],paired(both,1)))
    exposed=top(yc[:,:g],m)
    first_two=np.hstack((centers[:,:g],paired(exposed,1)))
    sides=paired(exposed,2)
    inner=np.stack([take(readings[:,:,i],exposed) for i in (0,2)],axis=2).reshape(rows,2*m)
    yield np.hstack((first_two,take(sides,top(inner,s))))
    hidden=np.argsort(-take(yc,exposed),axis=1)
    yield np.hstack((first_two,paired(take(exposed,hidden[:,:((s+1)//2)]),2)[:,:s]))
    b=ndtri(1-1/k)
    rho=np.sqrt(2.)/b
    scores=np.concatenate([(yc*(r/2)-b)/np.sqrt(1-r*r/2) for r in (rho,rho*rho)],axis=1)
    pair_ids=top(scores,(k-h)//2)
    eligible=take(scores,pair_ids)>-b
    group=pair_ids%h
    offset=1+pair_ids//h
    options=np.stack((5*group+2-offset,5*group+2+offset),axis=2).reshape(rows,-1)
    seen=np.repeat(eligible,2,axis=1)
    fresh=5*h+np.cumsum(~seen,axis=1)-1
    yield np.hstack((centers[:,:h],np.where(seen,options,fresh)))

def run(k,seq):
    st=time.process_time()
    state,noise=(np.random.default_rng(child) for child in seq.spawn(2))
    b=ndtri(1-1/k)
    r=np.sqrt(2.)/b
    best=np.empty((replicates,6))
    fingerprints=[]
    for i in range(0,replicates,rows):
        x=state.normal(size=(rows,k,5))
        for j in range(1,5):
            x[:,:,j]=np.sqrt(1-r*r)*x[:,:,j]+r*x[:,:,j-1]
        y=x[:,:,1:4]+noise.normal(size=(rows,k,3))
        x=x.reshape(rows,-1)
        best[i:i+rows,0]=x.max(axis=1)
        versions=[]
        for j,idx in enumerate(plan(k,y),1):
            assert idx.shape==(rows,k) and idx.min()>=0 and idx.max()<5*k
            best[i:i+rows,j]=take(x,idx).max(axis=1)
            versions.append(sha256(np.sort(idx,axis=1).astype('<i4').tobytes()).hexdigest())
        fingerprints.append(versions)
    filename=root/('k%d.npz'%k)
    with filename.open('xb') as file:
        np.savez(file,scores=best,hashes=np.array(fingerprints))
    print(k,'replicates',replicates,'process seconds',time.process_time()-st,flush=True)

if __name__=='__main__':
    seed=int((root/'seed.txt').read_text().strip(),16)
    for k,seq in zip((256,4096),np.random.SeedSequence(seed).spawn(2)):
        run(k,seq)
