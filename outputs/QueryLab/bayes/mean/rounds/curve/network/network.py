"""Design and decision rules for the connected network trial."""
import os
for k in ('VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS',
          'BLIS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
from pathlib import Path
import json, time, ctypes as ct
import numpy as np
from scipy.linalg import solve
from scipy.linalg.lapack import dposv
from scipy.ndimage import gaussian_filter1d
import exact_graph_cov, exact_graph_draw
from net_quintic import evaluate, peak
from contextlib import contextmanager
BASE=Path(__file__).resolve().parent
REC=BASE/'records'
STAR=[[0,i,8] for i in range(1,6)]
HELD=json.loads((BASE/'held_graph.json').read_text())['edges']
SIGMA=.35
KAPPA=7.
COST={}
@contextmanager
def charge(name):
    c,w=time.process_time(),time.perf_counter()
    try:
        yield
    finally:
        t=COST.setdefault(name,[0.,0.,0])
        t[0]+=time.process_time()-c
        t[1]+=time.perf_counter()-w
        t[2]+=1

def rng(*args):
    return np.random.default_rng([36497231]+list(args))

def scalar(x):
    return x.item() if isinstance(x,np.generic) else x.tolist()

def dump(name,x):
    (REC/name).write_text(json.dumps(x,indent=1,default=scalar,allow_nan=False)+'\n')

def read(name):
    return json.loads((REC/name).read_text())

def rows(edges,rate):
    return np.concatenate([np.column_stack((np.full(n*rate//8+1,i),
                           np.arange(n*rate//8+1)/rate)) for i,(_,_,n) in enumerate(edges)])

def cquant(w,p):
    # Piecewise uniform quantiles over equal-size bins.
    c=np.cumsum(w)
    x=np.asarray(p)*c[-1]
    i=np.minimum(np.searchsorted(c,x,'right'),len(c)-1)
    return i+1-(c[i]-x)/w[i]

def arclist(lengths,weight,number):
    mass=np.array([x.sum() for x in weight])
    count=number*mass/mass.sum()
    n=np.floor(count).astype(int)
    n[np.argsort(n-count,kind='stable')[:number-n.sum()]]+=1
    out=[]
    for e,k in enumerate(n):
        if k:
            c=cquant(weight[e],np.arange(1,k+1)/(k+1))
            out.extend((e,float(u)) for u in lengths[e]*c/len(weight[e]))
    return np.asarray(out,dtype=float).reshape(-1,2)

class Network:
    def __init__(self,graph,table=True):
        self.graph=graph
        self.gid=['star','held'].index(graph)
        self.edges=[STAR,HELD][self.gid]
        self.L=np.array([n/8 for _,_,n in self.edges])
        self.start=np.cumsum(np.r_[0.,self.L])
        self.bins=(self.L*32).astype(int)
        self.model=exact_graph_cov.make(self.edges,KAPPA)
        self.std=self.model.scale()
        self.samplers={}
        vertices={}
        for i,(a,b,_) in enumerate(self.edges):
            vertices.setdefault(a,(i,0.))
            vertices.setdefault(b,(i,self.L[i]))
        self.vertices=np.array([vertices[i] for i in sorted(vertices)])
        assert len(self.vertices)==6
        self.uniform=[np.ones(c) for c in self.bins]
        if table:
            t=rows(self.edges,256)
            self.table=np.ascontiguousarray(self.cov(t))
            self.lib=ct.CDLL(str(REC/'bilinear.dylib'))
            self.lib.fill.argtypes=[ct.c_int]*3+[ct.c_void_p]*3+[ct.c_double,ct.c_void_p]
            self.lib.fill.restype=None
    def cov(self,x,y=None):
        return self.model.matrix(x,y)/self.std**2
    def sample(self,rate,count,*stream):
        if rate not in self.samplers:
            self.samplers[rate]=exact_graph_draw.make(self.edges,KAPPA,rate)
        paths=self.samplers[rate].draw(rng(self.gid,*stream),count)
        for p in paths:
            p/=self.std
        return paths
    def locate(self,s):
        e=np.minimum(np.searchsorted(self.start,s,'right')-1,len(self.L)-1)
        return np.stack([e,s-self.start[e]],axis=-1)
    def density(self):
        with charge('density.training'):
            hist=np.zeros(sum(self.bins))
            num=np.zeros_like(hist)
            leaf=0
            for j in range(128):
                paths=self.sample(128,512,1,j)
                v,e,x,a=peak(paths,128)
                keep=(x>0)&(x<self.L[e])
                leaf+=int((~keep).sum())
                ix=np.minimum((32*x).astype(int),self.bins[e]-1)+(32*self.start[e]).astype(int)
                np.add.at(hist,ix[keep],1/np.maximum(a[keep],1.e-6))
                np.add.at(num,ix[keep],1.)
            weights=(hist+.01*hist.mean())**(2/3)
            weights/=weights.sum()
            out=dict(weight=weights,counts=num,inverse=hist,vertices=leaf,n=65536,
                     scale=self.std,edges=self.edges)
            dump(self.graph+'_density.json',out)
            self.set_density(out)
    def set_density(self,out):
        self.weight=np.split(np.array(out['weight']),np.cumsum(self.bins)[:-1])
    def variance(self,n):
        candidates=rows(self.edges,64)
        drop=(candidates[:,1]<=0)|(candidates[:,1]>=self.L[candidates[:,0].astype(int)])
        x=np.vstack([self.vertices,candidates[~drop]])
        k=self.cov(x)
        prev=[]
        for i in range(n):
            score=k.diagonal().copy()
            score[prev]=-np.inf
            j=i if i<len(self.vertices) else int(np.argmax(score))
            prev.append(j)
            k-=np.outer(k[:,j],k[j])/(k[j,j]+SIGMA**2)
        return x[prev]
    def first(self,method,n):
        if method=='variance':return self.variance(n)
        assert method in ('density','length')
        w=self.weight if method=='density' else self.uniform
        return np.vstack([self.vertices,arclist(self.L,w,n-len(self.vertices))])
    def condition(self,loc,rate):
        k=self.cov(loc)+SIGMA**2*np.eye(len(loc))
        return solve(k,self.cov(loc,rows(self.edges,rate)),assume_a='pos')
    def rec(self,loc,observed,exact=False):
        # At visited sites posterior mean is y - sigma^2 (K+sigma^2 I)^-1 y.
        m,n=observed.shape
        if exact:
            S=np.stack([self.cov(t)+SIGMA**2*np.eye(n) for t in loc])
        else:
            e=loc[:,:,0].astype(np.intp)
            pos=loc[:,:,1]*256
            i=np.minimum(pos.astype(int),(self.L[e]*256).astype(int)-1)
            f=np.ascontiguousarray(pos-i)
            idx=np.ascontiguousarray(i+e+256*self.start[e],dtype=np.int32)
            S=np.empty((m,n,n))
            self.lib.fill(m,n,len(self.table),idx.ctypes.data,f.ctypes.data,
                          self.table.ctypes.data,SIGMA**2,S.ctypes.data)
        coef=observed.copy(order='C')
        for i in range(m):
            _,r,info=dposv(S[i].T,coef[i,:,None],lower=1,overwrite_a=1,overwrite_b=1)
            if info:raise ArithmeticError(info)
            coef[i]=r[:,0]
        post=observed-SIGMA**2*coef
        return post.argmax(1),post

def grid_view(paths,ratio):
    return [p[:,::ratio] for p in paths]

def bank(net,phase,j):
    draws=net.sample(128,256,phase,3,j)
    eps=rng(net.gid,phase,4,j).normal(0,SIGMA,(256,200))
    return draws,eps

def trajectory(net,phase,j,rate):
    paths=net.sample(rate,64,phase,1,j)
    eps=rng(net.gid,phase,2,j).normal(0,SIGMA,(64,200))
    return paths,eps

def residual(bnk,first,cond,rate):
    paths,noise=bnk
    base=np.concatenate([p[:,::128//rate,0] for p in paths],axis=1)
    y=evaluate(paths,128,first)+noise[:,:len(first)]
    a=base-y@cond
    return np.vstack([a,-a])

def placements(net,mu,dev,k,rate):
    # Use overlapping posterior modes only via the simulated winner distribution.
    m,d=mu.shape
    cols=np.arange(d)
    e=np.repeat(np.arange(len(net.L)),(net.L*rate).astype(int)+1)
    starts=(net.start[:-1]*rate).astype(int)+np.arange(len(net.L))
    pos=cols-starts[e]
    valid=(pos>0)&(pos<net.L[e]*rate)
    bins=int(net.start[-1]*rate)
    hist=np.zeros((m,bins))
    pick=(np.arange(k)+.5)/k
    for j in range(0,m,8):
        z=mu[j:j+8,None,:]+dev[None,:,:]
        a=z.argmax(axis=-1)
        i,u=np.nonzero(valid[a])
        b=a[i,u]
        v=z[i,u,b]
        l=z[i,u,b-1]
        r=z[i,u,b+1]
        c=np.maximum(2*v-l-r,1e-15)
        # Linear binning to the two closest bin centers on this edge.
        s=np.clip(pos[b]+.5*(r-l)/c-.5,0,net.L[e[b]]*rate-1)
        lo=s.astype(int)
        frac=s-lo
        ind=lo+(net.start[e[b]]*rate).astype(int)
        np.add.at(hist,(j+i,ind),c*(1-frac))
        np.add.at(hist,(j+i,np.minimum(ind+1,bins-1)),c*frac)
    for a,b in zip(net.start[:-1],net.start[1:]):
        sl=slice(int(a*rate),int(b*rate))
        hist[:,sl]=gaussian_filter1d(hist[:,sl],sigma=rate/64,axis=1,mode='reflect')
    weights=np.cbrt(hist+np.maximum(1e-10*hist.mean(axis=1,keepdims=True),1e-30))
    s=np.stack([cquant(t,pick)/rate for t in weights])
    return net.locate(s)

def act(net,paths,noise,rate,bnk,first,cond,T,drate,label):
    n=len(first)
    with charge(label+'.posterior'):
        raw=evaluate(paths,rate,first)
        y=raw+noise[:,:n]
        dev=residual(bnk,first,cond,drate)
        mu=y@cond
    with charge(label+'.placement'):
        sec=placements(net,mu,dev,T-n,drate)
    return raw,sec

def score(net,paths,noise,rate,first,raw,sec,best,label,rec=True):
    n=len(first)
    with charge(label+'.score'):
        f=np.column_stack((raw,evaluate(paths,rate,sec)))
        g=best-f.max(1)
        if np.min(g)<-1.e-8:raise ValueError(('peak',g.min()))
        gap=np.maximum(g,0)
        before=np.maximum(0,best-raw.max(1))
        plan=np.concatenate([np.broadcast_to(first,(len(sec),*first.shape)),sec],axis=1)
    if not rec:return gap,before
    with charge(label+'.recommend'):
        ix,_=net.rec(plan,f+noise[:,:f.shape[1]])
        rgap=np.maximum(0,best-f[np.arange(len(f)),ix])
    return gap,before,rgap,ix,plan

