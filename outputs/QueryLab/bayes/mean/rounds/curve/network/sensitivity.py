"""Paired checks with finer posterior, latent scoring, and recommendation grids."""
from run import *
import sys
def verify(graph):
    t0=time.process_time(),time.perf_counter()
    designs=read(graph+'_designs.json')
    net=Network(graph)
    assert len(net.vertices)==6
    base=plans()
    data=np.load(REC/('eval_'+graph+'.npz'))
    second=np.load(REC/('lists_'+graph+'.npz'))
    ss=(2,2,512)
    stats={name:np.zeros(ss) for name in (
           'fine','coarse','double','base','recbase','recfine','reccoarse',
           'double_rec','pilot_gap','double_step','firstdiff')}
    exact=[]
    fixed={};mismatch=False
    for t,T in enumerate(TS):
        for i,(a,f) in enumerate(base[t][:2]):
            first=np.array(designs['first'][str((t,a,f))])
            fixed[t,i]=(first,net.condition(first,64),net.condition(first,128))
    for j in range(8):
        sl=slice(j*64,(j+1)*64)
        pf,eps=trajectory(net,5,j,1024)
        half=grid_view(pf,2)
        coarse=grid_view(pf,4)
        p0,eps0=trajectory(net,5,j,512)
        assert np.array_equal(eps,eps0)
        for x,y in zip(half,p0):
            assert np.max(np.abs(x-y))<1e-10
        best=peak(half,512)[0]
        assert np.max(abs(best-data['maximum'][sl]))<1e-10
        b=bank(net,5,j)
        for t,T in enumerate(TS):
            for i,(a,f) in enumerate(base[t][:2]):
                first,cond,cond2=fixed[t,i]
                raw,sec=act(net,half,eps,512,b,first,cond,T,64,'verify')
                v=second[str((t,a,f))][sl]
                err=np.max(abs(sec[:,:,1]+net.start[sec[:,:,0].astype(int)]-v))
                if err>1e-9:raise AssertionError(('list replay',err))
                gap,before,rgap,ix,plan=score(net,half,eps,512,first,raw,sec,best,'verify')
                assert np.max(abs(gap-data['gap'][t,i,sl]))<1e-10
                assert np.max(abs(rgap-data['rec'][t,i,sl]))<1e-10
                ii=(t,i,sl)
                stats['base'][ii]=gap
                stats['recbase'][ii]=rgap
                stats['pilot_gap'][ii]=before
                for label,q,r in [('coarse',coarse,256),('fine',pf,1024)]:
                    v=evaluate(q,r,plan)
                    truth=peak(q,r)[0]
                    stats[label][ii]=truth-v.max(1)
                    stats['rec'+label][ii]=truth-v[np.arange(64),ix]
                    if label=='fine':stats['firstdiff'][ii]=np.max(abs(raw-v[:,:len(first)]),1)
                # A different decision mesh. Use the same bank, latent path and readings.
                raw2,sec2=act(net,half,eps,512,b,first,cond2,T,128,'double')
                assert np.max(abs(raw2-raw))<1e-11
                gap2,_,r2,_,_=score(net,half,eps,512,first,raw,sec2,best,'double')
                stats['double'][ii]=gap2
                stats['double_rec'][ii]=r2
                stats['double_step'][ii]=np.mean(abs(
                    sec[:,:,1]+net.start[sec[:,:,0].astype(int)]-
                    sec2[:,:,1]-net.start[sec2[:,:,0].astype(int)]),1)
                if j==0:
                    true=evaluate(half,512,plan)
                    y=true+eps[:,:T]
                    u,approx=net.rec(plan,y)
                    v,correct=net.rec(plan,y,exact=True)
                    assert np.array_equal(u,ix)
                    exact.append(dict(T=T,method=a,n=len(u),different=int(np.sum(u!=v)),
                                 maximum_error=np.max(abs(correct-approx)),
                                 mean_abs_error=np.mean(abs(correct-approx)),
                                 gap_exact=np.mean(best-true[np.arange(64),v]),
                                 gap_approx=np.mean(rgap)))
    s={}
    for v in ('base','fine','coarse','double','recbase','recfine','reccoarse','double_rec'):
        m=stats[v].mean(-1)
        s[v]=dict(means=m,ratio_avg=np.mean(m[:,0]/m[:,1]))
    for v,r in [('coarse','base'),('fine','base'),('double','base'),
                ('recfine','recbase'),('reccoarse','recbase'),('double_rec','recbase')]:
        d=stats[v]-stats[r]
        s[v]['paired_change']=dict(maxabs=np.abs(d).max(),mae=np.abs(d).mean(-1),mean=d.mean(-1))
    s['maximum_change_in_first_inputs']=stats['firstdiff'].max()
    s['recommendation']=exact
    np.savez(REC/('checks_'+graph+'.npz'),**stats)
    s['time']=clock(t0)
    dump('checks_'+graph+'.json',s)
    print(graph,'replayed',s['base']['ratio_avg'],s['double']['ratio_avg'])
if __name__=='__main__':verify(sys.argv[1])

