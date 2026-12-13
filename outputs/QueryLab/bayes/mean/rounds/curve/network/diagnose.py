"""Descriptive checks. No policy decisions are made by this script."""
from run import *
from scipy.linalg import cholesky, solve_triangular

def deriv(net,x,step):
    e=x[:,0].astype(int)
    a=x.copy()
    a[:,1]=np.clip(x[:,1]-step/2,0,net.L[e]-step)
    b=a.copy()
    b[:,1]+=step
    var=[]
    for i in range(0,len(e),128):
        u,v=a[i:i+128],b[i:i+128]
        var.append((net.cov(u).diagonal()+net.cov(v).diagonal()-2*net.cov(u,v).diagonal())/step**2)
    return (a,b,step,np.concatenate(var))

def S_at(net,pair,first):
    a,b,h,var=pair
    cc=(net.cov(b,first)-net.cov(a,first))/h
    l=cholesky(net.cov(first)+SIGMA**2*np.eye(len(first)),lower=True)
    v=var-(solve_triangular(l,cc.T,lower=True)**2).sum(0)
    return v

def share(y):
    return np.sort(y)[-int(np.ceil(len(y)*.01)):].sum()/y.sum()

def check(name):
    net=Network(name,False)
    plans0=read(name+'_designs.json')
    firsts=plans0['first']
    dens=read(name+'_density.json')
    out={}
    with np.load(REC/('eval_'+name+'.npz')) as f:
        x=f['location']
        leaf=f['leaf']
        A=f['curvature']
        n=len(A)
        e=x[:,0].astype(int)
        end=np.array([net.edges[t][int(x[i,1]>0)] for i,t in enumerate(e)])
        degree=np.bincount(np.array(net.edges)[:,:2].ravel())
        assert np.all(degree[end[leaf]]==1)
        assert np.all(A>0)
        x=x[~leaf]
        a=A[~leaf]
        e=x[:,0].astype(int)
        ind=((net.start[e]+x[:,1])*32).astype(int)
        learned=32*np.array(dens['weight'])[ind]
        geom=1/a/np.sqrt(learned)
        even=np.sqrt(5.)/a
        keep=np.arange(len(a))!=np.argmin(a)
        out.update(calibration_ratio=geom.sum()/even.sum(),
                   calibration_ratio_without_largest_inverse=geom[keep].sum()/even[keep].sum(),
                   inverse_top_share_percent=share(1/a)*100,leaf_count=int(leaf.sum()),
                   interior_count=len(a),max_weighted_mass=float(np.max(1/a)/np.sum(1/a)))
        pair=deriv(net,x,1e-4)
        short=deriv(net,x[:512],5e-5)
        obs={}
        for t,T in enumerate(TS):
            panel={}
            obs[str(T)]=panel
            labels=['density','length','tuned','density_common','length_common']
            for i,(p,q) in enumerate(plans0['plans'][t]):
                first=np.asarray(firsts[str((t,p,q))])
                v=S_at(net,pair,first)
                v2=S_at(net,short,first)
                # The derivative at the exact leaf is identically zero.
                assert v.min()>-2e-5
                v=np.maximum(0,v)
                ideal=np.pi*np.sqrt(3)/4*np.sum(v/a)/n/(T-len(first))**2
                primary=f['gap'][t,i]
                panel[labels[i]]=dict(method=p,n=len(first),S_over_A=np.sum(v/a)/n,
                    local_proxy=ideal,observed=primary.mean(),observed_to_proxy=primary.mean()/ideal,
                    first=f['first'][t,i].mean(),rec=f['rec'][t,i].mean(),
                    openloop=f['openloop'][t,i].mean() if i<2 else None,
                    tail_share=share(primary),
                    fd_max_abs_change=np.abs(v[:len(v2)]-v2).max(),
                    median_first_distance_to_X=float(np.median(np.min(np.where(
                        x[:,0,None]==first[:,0],np.abs(x[:,1,None]-first[:,1]),np.inf),axis=1))))
            for one,two in [('density','length'),('density_common','length_common')]:
                panel[one+'/'+two]={key:panel[one][key]/panel[two][key] for key in
                   ('first','S_over_A','local_proxy','observed','rec')}
        out['panels']=obs
    return out

if __name__=='__main__':
    t0=time.process_time(),time.perf_counter()
    stats={graph:check(graph) for graph in ('star','held')}
    stats['time']=clock(t0)
    dump('diagnosis.json',stats)
    for g in ['star','held']:
        print(g,'local coefficient',stats[g]['calibration_ratio'])
        for t in ('100','200'):
            print(t,stats[g]['panels'][t]['density/length'])

