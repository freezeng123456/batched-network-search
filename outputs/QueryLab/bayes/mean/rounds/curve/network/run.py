"""Frozen development, policy lock, then a paired test on each graph."""
from network import *
import sys, hashlib

TS=(100,200)
FRAC=(.20,.35,.50,.65)
METHODS=('density','length','variance')
def manifest():
    content=(REC/'code.sha256').read_text()
    for line in content.splitlines():
        h,f=line.split(maxsplit=1)
        if hashlib.sha256((BASE/f.strip()).read_bytes()).hexdigest()!=h:raise RuntimeError(f)
    return hashlib.sha256(content.encode()).hexdigest()
def clock(t0):
    return dict(cpu=time.process_time()-t0[0],wall=time.perf_counter()-t0[1],charges=COST)
def begin(name,table):
    with charge('init'):
        net=Network(name,table)
    return net
def build(net,T,method,fraction):
    with charge('first_design.'+method):
        first=net.first(method,round(T*fraction))
    assert len(first)==round(T*fraction)
    with charge('first_condition'):
        cond=net.condition(first,64)
    return first,cond
def tune():
    h=manifest()
    t0=time.process_time(),time.perf_counter()
    net=begin('star',False)
    net.density()
    print('calibrated star density',clock(t0)['wall'],flush=True)
    policies={(t,a,f):build(net,T,a,f) for t,T in enumerate(TS) for a in METHODS for f in FRAC}
    gaps=np.zeros((2,len(METHODS),len(FRAC),1024))
    positions=np.full((2,len(METHODS),len(FRAC),1024,max(TS)),np.nan)
    for j in range(16):
        with charge('tune.trajectories'):
            paths,noise=trajectory(net,2,j,512)
            best=peak(paths,512)[0]
        with charge('tune.bank'):
            b=bank(net,2,j)
        sl=slice(j*64,(j+1)*64)
        for t,T in enumerate(TS):
            for i,a in enumerate(METHODS):
                for k,f in enumerate(FRAC):
                    first,cond=policies[t,a,f]
                    raw,sec=act(net,paths,noise,512,b,first,cond,T,64,'tune')
                    gaps[t,i,k,sl],_=score(net,paths,noise,512,first,raw,sec,best,'tune',False)
                    positions[t,i,k,sl,:len(sec[0])]=sec[:,:,1]+net.start[sec[:,:,0].astype(int)]
        if j%4==3:print('dev blocks',j+1,'elapsed',clock(t0)['wall'],flush=True)
    means=gaps.mean(-1)
    winners=[]
    for t in range(2):
        i,k=np.unravel_index(np.argmin(means[t]),means[t].shape)
        r=np.argmin(means[t,:2].mean(0))
        winners.append([METHODS[i],FRAC[k],FRAC[r]])
    with charge('tune.data'):
        np.savez(REC/'development.npz',gaps=gaps,second=positions)
        dump('development_designs.json',{str(key):v[0] for key,v in policies.items()})
    comp=dict(program=h,winners=winners,methods=METHODS,fractions=FRAC,ts=TS,means=means)
    dump('chosen.json',comp)
    dump('time_development.json',clock(t0))
    print('tuning complete',winners,clock(t0)['wall'],flush=True)
def plans():
    comp=read('chosen.json')
    if comp['program']!=manifest():raise RuntimeError('different program')
    if hashlib.sha256((REC/'chosen.json').read_bytes()).hexdigest()!=(REC/'chosen.sha256').read_text().split()[0]:
        raise RuntimeError('development result changed')
    return [[('density',.2),('length',.2),(method,f),('density',common),('length',common)]
            for method,f,common in comp['winners']]
def evaluate_panel(name):
    t0=time.process_time(),time.perf_counter()
    allp=plans()
    net=begin(name,True)
    if name=='star':net.set_density(read(name+'_density.json'))
    else:net.density()
    print(name,'density available',clock(t0)['wall'],flush=True)
    policies={(t,a,f):build(net,T,a,f) for t,T in enumerate(TS) for a,f in dict.fromkeys(allp[t])}
    stationary=[arclist(net.L,net.uniform,T-T//5) for T in TS]
    nb=128
    d={k:np.full((2,5,nb*64),np.nan) for k in ('gap','rec','first','openloop')}
    d.update(maximum=np.zeros(nb*64),leaf=np.zeros(nb*64,dtype=bool),
             recommend=np.zeros((2,5,nb*64),np.int16),
             location=np.zeros((nb*64,2)),curvature=np.zeros(nb*64))
    # Store the second coordinates; the first coordinates and policy map are in JSON.
    coords={(t,a,f):np.empty((nb*64,TS[t]-len(first))) for (t,a,f),(first,_) in policies.items()}
    dump(name+'_designs.json',dict(plans=allp,
        first={str(key):v[0] for key,v in policies.items()},no_feedback=stationary))
    for j in range(nb):
        sl=slice(j*64,(j+1)*64)
        with charge('eval.trajectories'):
            paths,noise=trajectory(net,5,j,512)
            best,e,x,c=peak(paths,512)
            d['maximum'][sl]=best
            d['leaf'][sl]=(x==0)|(x==net.L[e])
            d['location'][sl]=np.column_stack([e,x])
            d['curvature'][sl]=c
        with charge('eval.bank'):
            b=bank(net,5,j)
        for t,T in enumerate(TS):
            for i,(a,f) in enumerate(allp[t]):
                if (a,f) in allp[t][:i]:
                    k=allp[t].index((a,f))
                    for key in ('gap','rec','first','recommend'):
                        d[key][t,i,sl]=d[key][t,k,sl]
                    continue
                first,cond=policies[t,a,f]
                label=f'eval.{T}.{a}.{f}'
                raw,sec=act(net,paths,noise,512,b,first,cond,T,64,label)
                gap,before,rgap,ix,plan=score(net,paths,noise,512,first,raw,sec,best,label)
                for key,result in zip(('gap','rec','first','recommend'),(gap,rgap,before,ix)):
                    d[key][t,i,sl]=result
                coords[t,a,f][sl]=sec[:,:,1]+net.start[sec[:,:,0].astype(int)]
                if i<2:
                    openlist=np.broadcast_to(stationary[t],sec.shape)
                    d['openloop'][t,i,sl],_=score(net,paths,noise,512,first,raw,openlist,best,
                                                  'eval.no_feedback',False)
        if j%8==7:
            print(name,'test blocks',j+1,clock(t0)['wall'],flush=True)
    assert np.all(d['gap']<=d['rec']+1.e-12) and np.all(d['gap']<=d['first']+1.e-12)
    assert np.all(d['openloop'][:,:2]<=d['first'][:,:2]+1.e-12)
    with charge('eval.data'):
        np.savez(REC/('eval_'+name+'.npz'),**d)
        np.savez(REC/('lists_'+name+'.npz'),**{str(key):v for key,v in coords.items()})
    dump('time_'+name+'.json',clock(t0))
    print('complete',name,clock(t0)['wall'],flush=True)

if __name__=='__main__':
    if sys.argv[1]=='development':tune()
    else:evaluate_panel(sys.argv[1])

