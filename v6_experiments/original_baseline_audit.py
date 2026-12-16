"""Baseline audit for batched-network-search."""
import importlib.util, inspect, json, os, sys, time
from pathlib import Path
for _k in ("OPENBLAS_NUM","OMP_NUM","MKL_NUM","NUMEXPR_NUM","VECLIB_MAXIMUM"): os.environ[f"{_k}_THREADS"]="1"
import numpy as np
from numpy.random import default_rng as _rng
from scipy import sparse
from scipy.linalg import cho_solve as _cs, cholesky as _chol, eigh as _eigh, solve_triangular as _st

V6_EXP = ("MetricGraph","SparseMetricGraphSpectrum","MatrixFreeMetricGraphGP","IncrementalBatchKGOptimizer")
V5_EXP = ("build_benchmark_graphs","gp_posterior","optimize_batch_la_kg","run_single_trial_known_hp")
_AL = dict(p.split(":") for p in (
  "obs:obs_idx indices:obs_idx X:obs_idx y:obs_y values:obs_y noise:sigma noise_std:sigma "
  "batch_size:q mean:mu Sigma:cov candidates:avail num_nodes:n n_nodes:n adjacency:A adj:A "
  "laplacian:L metric_graph:graph n_eigs:k num_eigs:k rank:k m:k spec:spectrum model:gp").split())

def _js(x):
  if isinstance(x,dict): return {str(k):_js(v) for k,v in x.items()}
  if isinstance(x,(list,tuple,np.ndarray)): return [_js(v) for v in x]
  if isinstance(x,np.integer): return int(x)
  return (None if not np.isfinite(x) else round(float(x),6)) if isinstance(x,(np.floating,float)) else x

def _load(nm, path):
  if not path.is_file(): return None,f"missing:{path}"
  try:
    sp = importlib.util.spec_from_file_location(nm, str(path))
    m = importlib.util.module_from_spec(sp); sys.modules[nm] = m; sp.loader.exec_module(m)
    return m, None
  except Exception as e: return None, f"{type(e).__name__}:{e}"

def _call(fn, pool, lim=None):
  ps = inspect.signature(fn).parameters; kw, pos = {}, []
  for k, p in ps.items():
    if k=="self" or p.kind in (p.VAR_POSITIONAL,p.VAR_KEYWORD): continue
    ck = k if k in pool else _AL.get(k)
    if ck in pool:
      v = min(int(pool[ck]), max(4, lim-2)) if (lim and ck=="k") else pool[ck]
      (pos.append(v) if p.kind==p.POSITIONAL_ONLY else kw.__setitem__(k,v))
    elif p.default is p.empty: raise TypeError(f"missing '{k}'")
  return fn(*pos, **(pool if (any(p.kind==p.VAR_KEYWORD for p in ps.values()) and not kw and not pos) else kw))

def _batch(res, n, q, av):
  if isinstance(res,dict): res=next((res[k] for k in ("batch","indices","selected","points","best_batch") if k in res),res)
  elif isinstance(res,tuple) and res: res=res[0]
  aset, seen, out = set(map(int,av)), set(), []
  for i in list(np.asarray(res,int).ravel())+list(map(int,av)):
    if 0<=i<n and i in aset and i not in seen:
      seen.add(i); out.append(int(i))
      if len(out)==q: break
  return out

def _grid(s, kappa=1.2, nu=1.5):
  n = s*s; crd = np.array([[i//s,i%s] for i in range(n)], float)
  ed = [(y*s+x,(y+dy)*s+x+dx,1.0) for y in range(s) for x in range(s) for dy,dx in ((0,1),(1,0)) if y+dy<s and x+dx<s]
  u = [e[0] for e in ed]+[e[1] for e in ed]; v = [e[1] for e in ed]+[e[0] for e in ed]
  A = sparse.csr_matrix((np.ones(len(u)),(u,v)), shape=(n,n)); L = sparse.diags(np.asarray(A.sum(1)).ravel())-A
  ev, V = _eigh(L.toarray()); K = (V*(kappa**2+np.maximum(ev,0.0))**(-nu))@V.T; K = 0.5*(K+K.T)
  d = np.sqrt(np.maximum(np.diag(K),1e-12))
  return {"name":f"grid_{s}x{s}","n":n,"A":A,"L":L,"edges":ed,"coords":crd,"K":K/np.outer(d,d)+1e-6*np.eye(n),"kappa":kappa,"nu":nu}

def _gp(K, obs, y, sig):
  if not obs: return np.zeros(K.shape[0]), K.copy()
  idx = np.asarray(obs,int); L = _chol(K[np.ix_(idx,idx)]+(sig**2+1e-8)*np.eye(len(idx)), lower=True)
  Kno = K[:,idx]; V = _st(L, Kno.T, lower=True); cov = K-V.T@V
  return Kno@_cs((L,True),y), 0.5*(cov+cov.T)

def _oos_kg(mu, cov, b, sig, n_mc=192, seed=0):
  bi = np.asarray(b,int); L = _chol(cov[np.ix_(bi,bi)]+(sig**2+1e-8)*np.eye(len(bi)), lower=True)
  W = _st(L, cov[bi,:], lower=True); Z = _rng(seed).standard_normal((max(1,n_mc//2),len(bi)))
  return float(np.mean(np.max(mu[None,:]+np.vstack([Z,-Z])@W, axis=1))-np.max(mu))

def _kb_ucb(mu, cov, q, sig, av, beta=2.0):
  c, out, m = cov.copy(), [], np.zeros(len(mu),bool); m[av] = True
  for _ in range(q):
    i = int(np.argmax(np.where(m, mu+beta*np.sqrt(np.maximum(np.diag(c),0.0)), -np.inf)))
    out.append(i); m[i] = False; col = c[:,i]; c -= np.outer(col,col)/(float(c[i,i])+sig**2+1e-8)
  return out

def _greedy_kg(mu, cov, q, sig, av):
  gx, gw = np.polynomial.hermite.hermgauss(32); gx, gw = gx*np.sqrt(2.0), gw/np.sqrt(np.pi)
  base, sc = float(np.max(mu)), np.full(len(mu),-np.inf)
  for i in av:
    a = cov[:,i]/np.sqrt(max(float(cov[i,i])+sig**2,1e-12))
    sc[i] = float(gw@np.max(mu[:,None]+a[:,None]*gx[None,:], axis=0))-base
  return np.argsort(-sc)[:q].astype(int).tolist()

def run_audit() -> dict:
  pc = time.perf_counter; t0 = pc(); here = Path(__file__).resolve().parent
  v6,v6_e = _load("_v6",here/"improved_algo.py")
  v5,v5_e = _load("_v5",here.parent/"v5_experiments"/"improved_algo.py")
  v6_ok = v6 is not None and all(hasattr(v6,a) for a in V6_EXP)
  v5_ok = v5 is not None and all(hasattr(v5,a) for a in V5_EXP)
  skip = lambda m: (m=="v6_1" and not v6_ok) or (m=="v5_1" and not v5_ok)
  agg = lambda rs,es,ks: {"n_ok":len(rs),**{k:(float(np.mean([r[k] for r in rs])) if rs else None) for k in ks},"errors":es}

  def pick(m, g, obs, y, q, sig, av, sd, post=None):
    n,K,oa = g["n"],g["K"],np.asarray(obs,int)
    p = {**g,"obs_idx":oa,"obs_y":y,"q":q,"sigma":sig,"avail":av,"excluded":oa,"k":min(48,n-2),"lengthscale":1.0/g["kappa"],"variance":1.0,"seed":sd,"rng":_rng(sd)}
    if m=="v6_1":
      ed_arr = np.array([(u, v) for u, v, _ in g["edges"]], dtype=int)
      el_arr = np.array([w for _, _, w in g["edges"]], dtype=float)
      mg = v6.MetricGraph(num_nodes=n, edges=ed_arr, edge_lengths=el_arr)
      spec = v6.SparseMetricGraphSpectrum(graph=mg, num_modes=min(32, n-2), seed=sd)
      kc = v6.KernelComponent(kappa=g["kappa"], sigma=1.0, alpha=1)
      gp = v6.MatrixFreeMetricGraphGP(spectrum=spec, components=[kc], noise_std=sig)
      gp.fit(obs_idx=oa.tolist(), obs_y=np.asarray(y, float).tolist())
      posts = gp.posterior_on_active_set(cand_idx=av.tolist(), ref_idx=list(range(n)))
      opt = v6.IncrementalBatchKGOptimizer(n_qmc_in=64, n_qmc_oos=128, seed=sd)
      res = opt.select_batch(posteriors=posts, batch_size=q, cand_nodes=av.tolist())
      cand_res = getattr(res, "selected_nodes", getattr(res, "batch_nodes", getattr(res, "batch", res)))
      return _batch(cand_res, n, q, av)
    mu, cov = post if post else _gp(K,obs,y,sig)
    if m=="v5_1":
      Z = v5.make_antithetic_sobol_normals(128, q, sd)
      res5 = v5.optimize_batch_la_kg(mu=mu, cov=cov, sigma=sig, q=q, Z_qmc=Z, K=K, obs_idx=oa.tolist(), obs_y=np.asarray(y, float))
      return _batch(res5, n, q, av)
    if m=="kb_ucb": return _kb_ucb(mu,cov,q,sig,av)
    if m=="greedy_kg": return _greedy_kg(mu,cov,q,sig,av)
    return _rng(500+sd).choice(av,q,False).tolist()

  gA=_grid(12); nA,KA=gA["n"],gA["K"]; LA=_chol(KA+1e-6*np.eye(nA),lower=True)
  qA,rds,sigA,seeds=4,4,0.25,[0,1,2]
  mA=("v6_1","v5_1","kb_ucb","random"); rA,eA={m:[] for m in mA},{m:[] for m in mA}
  for sd in seeds:
    rng = _rng(100+sd); f = LA@rng.standard_normal(nA); fmax = float(np.max(f))
    eps = sigA*rng.standard_normal((rds+1,nA)); i0 = rng.choice(nA,4,False).tolist(); y0 = f[i0]+eps[0,i0]
    for m in mA:
      if skip(m): eA[m].append(str(v6_e if m=="v6_1" else v5_e)); continue
      obs, y, tm, ok = list(i0), y0.copy(), pc(), True
      for rd in range(rds):
        av = np.setdiff1d(np.arange(nA),obs)
        try: b = pick(m,gA,obs,y,qA,sigA,av,sd*31+rd)
        except Exception as e: eA[m].append(f"s={sd},r={rd}:{type(e).__name__}:{e}"); ok=False; break
        obs.extend(b); y = np.concatenate([y,f[b]+eps[rd+1,b]])
      if ok:
        mf,_ = _gp(KA,obs,y,sigA)
        rA[m].append({"simple_regret":fmax-float(np.max(f[obs])),"rec_regret":fmax-float(f[int(np.argmax(mf))]),"time_s":pc()-tm})
  sumA = {m:agg(rA[m],eA[m],("simple_regret","rec_regret","time_s")) for m in mA}

  gB=_grid(10,1.0,1.5); nB,KB,cB,qB,sigB=gB["n"],gB["K"],gB["coords"],8,0.7
  fB = 2.5*(np.exp(-0.25*np.sum((cB-[2.,2.])**2,1))+np.exp(-0.25*np.sum((cB-[7.,7.])**2,1)))
  mB=("v6_1","v5_1","greedy_kg"); rB,eB={m:[] for m in mB},{m:[] for m in mB}
  for sd in seeds:
    rng = _rng(900+sd); obs = rng.choice(nB,4,False).tolist(); y = fB[obs]+sigB*rng.standard_normal(4)
    av = np.setdiff1d(np.arange(nB),obs); post = _gp(KB,obs,y,sigB)
    for m in mB:
      if skip(m): eB[m].append(str(v6_e if m=="v6_1" else v5_e)); continue
      tm = pc()
      try: b = pick(m,gB,obs,y,qB,sigB,av,sd+17,post); rB[m].append({"oos_kg":_oos_kg(post[0],post[1],b,sigB,192,700+sd),"time_s":pc()-tm})
      except Exception as e: eB[m].append(f"s={sd}:{type(e).__name__}:{e}")
  sumB = {m:agg(rB[m],eB[m],("oos_kg","time_s")) for m in mB}

  checks = []
  chk = lambda nm,cat,thr,act,ok,det: checks.append({"name":nm,"category":cat,"threshold":thr,"actual":_js(act),"passed":bool(ok),"detail":det})
  chk("v6_exports","setup","4 exports",v6_ok,v6_ok,v6_e or "ok")
  chk("v5_exports","setup","4 exports",v5_ok,v5_ok,v5_e or "ok")
  O,H,S,R = "original_problem","head_to_head","strong_baseline","runtime"
  for nm,cat,d,k,ref,op,sc in [
    ("cl_v6_vs_random_sr",O,sumA,"simple_regret","random","<=",1.0),("cl_v6_vs_v5_sr",H,sumA,"simple_regret","v5_1","<=",1.0),
    ("cl_v6_vs_kb_ucb_sr",S,sumA,"simple_regret","kb_ucb","<=",1.0),("cl_v6_vs_v5_rec",O,sumA,"rec_regret","v5_1","<=",1.0),
    ("cl_v6_vs_v5_time",R,sumA,"time_s","v5_1","<=",1.0),("q8_v6_vs_greedy_kg",S,sumB,"oos_kg","greedy_kg",">=",1.0),
    ("q8_v6_vs_v5_kg",H,sumB,"oos_kg","v5_1",">=",0.95),("q8_v6_vs_v5_time",R,sumB,"time_s","v5_1","<=",1.0)]:
    a,b = d["v6_1"][k], d[ref][k]; thr = f"v6_1 {k}{op}{'' if sc==1.0 else f'{sc}*'}{ref}"
    if a is None or b is None: chk(nm,cat,thr,{"v6_1":a,ref:b},False,"missing")
    else: chk(nm,cat,thr,{"v6_1":a,ref:b},(a<=b*sc+1e-6) if op=="<=" else (a>=b*sc-1e-6),f"v6_1={a:.4f} vs {ref}={b:.4f}")
  el = pc()-t0; chk("runtime_budget",R,"<10s",el,el<10.0,f"{el:.3f}s")
  return _js({
    "repo":"batched-network-search",
    "original_problem_alignment":{
      "problem":"Batched search on lines, manifolds and networks",
      "primary_loss":"Simple Regret (max f_true - max_visited f_true)",
      "secondary_loss":"Rec Regret (max f_true - f_true(argmax mu_T))",
      "closed_loop":{"graph":gA["name"],"n":nA,"q":qA,"rounds":rds,"sigma":sigA,"seeds":seeds},
      "q8_synergy":{"graph":gB["name"],"n":nB,"q":qB,"sigma":sigB,"seeds":seeds}},
    "comparisons":{"closed_loop_q4_4rounds":sumA,"single_round_q8_synergy":sumB},
    "checks":checks,"summary":{"passed":sum(c["passed"] for c in checks),"total":len(checks),"failed":[c["name"] for c in checks if not c["passed"]]},
    "elapsed_s":el})

if __name__=="__main__": print(json.dumps(run_audit(),indent=2,ensure_ascii=False))
