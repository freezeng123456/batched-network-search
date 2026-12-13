"""Independent replay from saved connected-network trial arrays, without field simulation."""
import os,time
t0,c0=time.perf_counter(),time.process_time()
for env in ["OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS","BLIS_NUM_THREADS"]:
    os.environ[env]="1"
import numpy as np
import json,hashlib,math
from pathlib import Path
here=Path(__file__).resolve().parent
base=here
r=base/'records'
N,B,S=8192,128,20000
ts=[100,200]
policies=['D','L','Tuned','Dc','Lc']
pairs=[(0,1),(3,4),(0,2),(1,2),(0,3),(1,4),(2,3),(2,4),(0,4),(1,3)]
def read_json(path):
    return json.loads(path.read_text())
def block_count(seed):
    index=np.random.default_rng(seed).integers(0,B,(S,B))
    counts=np.bincount((index+B*np.arange(S)[:,None]).ravel(),minlength=S*B).reshape(S,B)
    assert (counts.sum(1)==B).all()
    return counts.astype(float)
def report(x,draws):
    ci=np.percentile(draws,[2.5,97.5],axis=0)
    return np.stack((np.asarray(x),*ci),axis=-1).tolist()
def tails(x,y):
    # Same paths dropped in both arms, preserving pairing. Post-hoc diagnostics only.
    order=np.argsort(np.abs(x-y))[::-1]
    idx=order[:math.ceil(.01*len(x))]
    ratio_without=lambda ids: (x.sum()-x[ids].sum())/(y.sum()-y[ids].sum())
    return dict(top_abs_diff_share=np.abs(x-y)[idx].sum()/np.abs(x-y).sum() if (x!=y).any() else None,
                ratio_omit_largest_absolute_differences=ratio_without(idx),
                ratio_omit_largest_either_gap=ratio_without(np.argsort(np.maximum(x,y))[-len(idx):]),
                n_top=len(idx),n_left_better=int((x<y).sum()),n_ties=int((x==y).sum()),n_right_better=int((x>y).sum()))
def distribution(x):
    def top(n):
        return np.sort(x)[-n:].sum()/x.sum() if x.sum() else None
    return {'top_share':top(math.ceil(.01*len(x))),'top_share_floor':top(math.floor(.01*len(x))),
            'largest_share':top(1),'q50_q95_q99_max':np.quantile(x,[.5,.95,.99,1.]).tolist()}
def collect(data,mask,counts):
    # Matrices T x policy x path. Keep common blocks across all budgets and policies.
    n=mask.reshape(B,-1).sum(1)
    packed=np.moveaxis((data*mask).reshape(2,-1,B,N//B).sum(3),2,0)
    means=packed.sum(axis=0)/n.sum()
    boot=(counts@packed.reshape(B,-1)).reshape(S,*means.shape)/(counts@n)[:,None,None]
    loo=(packed.sum(axis=0)-packed)/(n.sum()-n)[:,None,None]
    out={'means':report(means,boot),'contrasts':{}}
    for a,b in pairs:
        if max(a,b)>=means.shape[1] or not np.all(means[:,b]): continue
        f=lambda x:x[...,a]/x[...,b]
        d=lambda x:x[...,a]-x[...,b]
        ratios=f(means)
        reps=f(boot)
        lo=f(loo)
        def span(z):
            return np.stack((z.min(axis=0),z.max(axis=0)),axis=-1).tolist()
        out['contrasts'][policies[a]+'/'+policies[b]]={
            'ratio':report(ratios,reps),'delta':report(d(means),d(boot)),
            'average_ratio':report(ratios.mean(),reps.mean(axis=1)),
            'loo_ratio':span(lo),'loo_average_ratio':span(lo.mean(axis=1)),
            'loo_reversals':(((lo-1)*(ratios-1))<0).sum(0).tolist()}
    return out
def verify_tuning():
    chosen=read_json(r/'chosen.json')
    with np.load(r/'development.npz') as file:
        tune=file['gaps']
    assert tune.shape==(2,3,4,1024)
    means=tune.mean(axis=-1)
    np.testing.assert_allclose(means,chosen['means'],rtol=1e-13,atol=0)
    answer=[]
    for table in means:
        m,f=np.unravel_index(table.argmin(),table.shape)
        common=table[:2].sum(axis=0).argmin()
        answer.append([['density','length','variance'][m],[.2,.35,.5,.65][f],[.2,.35,.5,.65][common]])
    assert answer==chosen['winners']
    for name in ['development','chosen','plan']:
        for ln in (r/f'{name}.sha256').read_text().splitlines():
            h,path=ln.split()
            assert hashlib.sha256((base/path).read_bytes()).hexdigest()==h
    return answer
def designs(g,winners,edges):
    plans=read_json(r/f'{g}_designs.json')
    ref=read_json(r/'development_designs.json')
    sizes=np.array([l/8 for u,v,l in edges])
    train=read_json(r/f'{g}_density.json')
    assert train['edges']==edges and sum(train['counts'])+train['vertices']==train['n']==65536
    inv=np.array(train['inverse'])
    w=(inv+.01*inv.mean())**(2/3)
    w/=w.sum()
    np.testing.assert_allclose(w,train['weight'],atol=1e-15,rtol=0)
    mass=np.split(w,np.cumsum((32*sizes).astype(int))[:-1])
    edge_masses=np.array([m.sum() for m in mass])
    for i,(t,(winner,frac,common)) in enumerate(zip(ts,winners)):
        expected=[['density',.2],['length',.2],[winner,frac],['density',common],['length',common]]
        assert plans['plans'][i]==expected
        assert len(plans['no_feedback'][i])==.8*t
        for m,p in expected:
            key=str((i,m,p))
            points=plans['first'][key]
            assert len(points)==int(t*p)
            if g=='star': assert points==ref[key]
            assert points[:6]==plans['first']["(0, 'density', 0.2)"][:6]
            verts=[edges[int(e)][0 if x==0 else 1] for e,x in points[:6]]
            assert sorted(verts)==list(range(6))
            assert all(x==0 or x==sizes[int(e)] for e,x in points[:6])
            assert all(0<x<sizes[int(e)] for e,x in points[6:])
            if m=='length':
                real=(len(points)-6)*sizes/sizes.sum()
                amounts=np.floor(real).astype(int)
                amounts[np.argsort(-(real-amounts),kind='stable')[:len(points)-6-sum(amounts)]]+=1
                flat=[[j,l*k/(n+1)] for j,(n,l) in enumerate(zip(amounts,sizes)) for k in range(1,n+1)]
                np.testing.assert_allclose(flat,points[6:],atol=1e-14,rtol=0)
            elif m=='density':
                real=(len(points)-6)*edge_masses
                amounts=np.floor(real).astype(int)
                amounts[np.argsort(-(real-amounts),kind='stable')[:len(points)-6-sum(amounts)]]+=1
                flat=[]
                for j,(n,masses) in enumerate(zip(amounts,mass)):
                    knots=np.r_[0,np.cumsum(masses)]
                    for k in range(1,n+1):
                        q=knots[-1]*k/(n+1)
                        ix=np.searchsorted(knots,q)-1
                        flat.append([j,(ix+(q-knots[ix])/masses[ix])/32])
                np.testing.assert_allclose(flat,points[6:],atol=1e-14,rtol=0)
    return plans
def compute(g,seed,winners):
    edges=[[0,i,8] for i in range(1,6)] if g=='star' else read_json(base/'held_graph.json')['edges']
    plans=designs(g,winners,edges)
    with np.load(r/f'eval_{g}.npz') as file:
        a={k:file[k] for k in file}
    leaf=a['leaf']
    degree=np.bincount(np.array(edges)[:,:2].ravel())
    left,right,size=np.asarray(edges)[a['location'][:,0].astype(int)].T
    x=a['location'][:,1]
    vertex=(x==0)|(x==size/8)
    infer_leaf=((x==0)&(degree[left]==1))|((x==size/8)&(degree[right]==1))
    assert np.array_equal(infer_leaf,leaf)
    assert not (vertex&~leaf).any()
    assert (a['first']>=a['gap']).all() and (a['rec']>=a['gap']).all()
    assert (a['recommend']>=0).all() and (a['recommend']<np.array(ts)[:,None,None]).all()
    correct_leaf=a['recommend'][...,leaf]==np.where(x[leaf]==0,left[leaf],right[leaf])
    assert np.array_equal(correct_leaf,a['rec'][...,leaf]==0)
    for k in ['gap','rec','first','recommend']:
        assert np.array_equal(a[k][0,2],a[k][0,4]) and np.array_equal(a[k][1,2],a[k][1,1])
    counts=block_count(seed)
    num=leaf.reshape(B,-1).sum(1)
    result={'seed':seed,'leaf_n':int(leaf.sum()),'leaf_rate':report(leaf.mean(),counts@num/N)}
    result['maximum_mean']=report(a['maximum'].mean(),counts@a['maximum'].reshape(B,-1).sum(1)/N)
    for group,mask in [('all',np.ones(N,dtype=bool)),('open_edge',~leaf),('leaf',leaf)]:
        result[group]={}
        for target in ['gap','rec','first','openloop','gain','feedback','extra_rec']:
            if target=='gain': data=a['first']-a['gap']
            elif target=='feedback': data=(a['openloop']-a['gap'])[:,:2]
            elif target=='extra_rec': data=a['rec']-a['gap']
            elif target=='openloop': data=a[target][:,:2]
            else: data=a[target]
            assert np.isfinite(data).all()
            if group=='leaf' and target not in ('rec','extra_rec'):
                assert not np.any(data[...,leaf]);continue
            detail=collect(data,mask,counts)
            if target in ('gap','rec'):
                detail['tails']=[[distribution(v[mask]) for v in row] for row in data]
                detail['pair_tails']={policies[j]+'/'+policies[k]:[tails(row[j,mask],row[k,mask]) for row in data] for j,k in pairs[:4]}
            result[group][target]=detail
    return result
def crosscheck(result):
    """Read the existing analysis only after all independent computations finish."""
    ref=read_json(r/'contrasts.json')
    errors=[]
    def check(x,y):
        errors.extend(abs(np.array(x)-[y['estimate'],*y['ci95']]).tolist())
    names=dict(zip(['density','length','tuned','density_common','length_common'],policies))
    def lookup(k): return '/'.join(names[z] for z in k.split('/'))
    check(result['held']['all']['gap']['contrasts']['D/L']['average_ratio'],ref['primary_held_density_over_length'])
    assert not ref['primary_held_density_over_length']['transfer_gain']
    for g in ['star','held']:
        assert ref[g]['seed']==result[g]['seed'] and ref[g]['leaf_count']==result[g]['leaf_n']
        check(result[g]['leaf_rate'],ref[g]['leaf_frequency'])
        check(result[g]['maximum_mean'],ref[g]['maximum_mean'])
        for group in ['all','open_edge']:
            assert ref[g][group]['n']==(N if group=='all' else N-result[g]['leaf_n'])
            for i,t in enumerate(ts):
                for target,rec in ref[g][group]['by_budget'][str(t)].items():
                    key={'first_minus_gap':'gain','openloop_minus_gap':'feedback'}.get(target,target)
                    own=result[g][group][key]
                    for name,v in rec['means'].items():
                        check(own['means'][i][policies.index(names[name])],v)
                    for name,v in rec['pairs'].items():
                        pair=own['contrasts'][lookup(name)]
                        check(pair['delta'][i],v['difference'])
                        if key not in ['gain','feedback']: check(pair['ratio'][i],v['ratio'])
            for target,record in ref[g][group]['equal_budget_mean_ratios'].items():
                key={'first_minus_gap':'gain','openloop_minus_gap':'feedback'}.get(target,target)
                for name,v in record.items():
                    check(result[g][group][key]['contrasts'][lookup(name)]['average_ratio'],v)
    assert max(errors)<1e-12
    return dict(values=len(errors),max_abs_error=max(errors))
if __name__=='__main__':
    winners=verify_tuning()
    result={'tuned':winners,'policy_order':policies,'budget_order':ts}
    for g,seed in zip(['star','held'],[371752,371753]):
        z=compute(g,seed,winners)
        result[g]=z
        print(g,z['leaf_rate'])
        for target in ['gap','rec']:
            f=z['all'][target]
            print(target,f['contrasts']['D/L'],f['pair_tails']['D/L'])
            print("common",f['contrasts']['Dc/Lc'])
            print("shares",[[round(u['top_share'],4) for u in row] for row in f['tails']])
    print('raw statistics runtime',time.perf_counter()-t0,time.process_time()-c0)
    result['vs_reference']=crosscheck(result)
    print(result['vs_reference'])
    result['seconds']={'wall':time.perf_counter()-t0,'cpu':time.process_time()-c0}
    print(result['seconds'])
    r.joinpath("network_study_replay.json").write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')
