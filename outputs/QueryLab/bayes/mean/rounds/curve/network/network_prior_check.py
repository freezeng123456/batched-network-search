"""Read-only prior diagnostic. Run with python -B network_prior_check.py."""
import time
START = time.process_time(), time.perf_counter()
import hashlib
import json
import os
from pathlib import Path
import sys
for name in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
             "BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
HERE = Path(__file__).resolve().parent
BASE = HERE
sys.path.insert(0, str(BASE))
import network
import numpy as np
from scipy.linalg import solve_triangular
from scipy.stats import norm, chi2, nct

H = 1 / 8
K = 7.
TIMES = {}
last = START

def lap(label):
    global last
    now = time.process_time(), time.perf_counter()
    TIMES[label] = [a - b for a, b in zip(now, last)]
    last = now

def lattice(edges):
    # First occurrence per distinct vertex, with one new node per interior eighth.
    ids, loc, segments = {}, [], []
    for e, (a,b,n) in enumerate(edges):
        chain = []
        for i in range(n+1):
            key = a if i == 0 else b if i == n else (e,i)
            if key not in ids:
                ids[key] = len(ids)
                loc.append((e,i*H))
            chain.append(ids[key])
        segments.extend(zip(chain[:-1],chain[1:]))
    A = np.zeros((len(ids),len(ids)))
    for i,j in segments:
        A[i,j] += 1.
        A[j,i] += 1.
    return np.array(loc), A

def spectral(A, cutoff=1024):
    """Kirchhoff resolvent at subdivision nodes via normalized adjacency."""
    d = A.sum(1)**(-.5)
    lam, V = np.linalg.eigh(A*d[:,None]*d[None,:])
    theta = np.arccos(np.clip(lam,-1,1))
    n = np.arange(-cutoff,cutoff+1)
    S = ((K*K + ((theta[:,None] + 2*np.pi*n)/H)**2)**-3).sum(1)
    F = d[:,None]*V
    raw = (F * (2/H*S)) @ F.T
    # Log determinant derivative adds (edges - nodes) Dirichlet traces.
    M = int(A.sum()/2)
    length = M*H
    correction = ((K*K + (np.pi*np.arange(1,cutoff+1)/H)**2)**-3).sum()
    trace = S.sum() + (M-len(A))*correction
    r = 2*(H/(2*np.pi))**6/(5*(cutoff-.5)**5)
    return raw, np.sqrt(trace/length), dict(
        cutoff=cutoff, raw_entry_tail_bound=2*r/H,
        raw_trace_tail_bound=len(A)*r + abs(M-len(A))*(H/np.pi)**6/(5*cutoff**5))

class Basis:
    """Pass each unit input through the production sampler as a separate path."""
    def __init__(self,m):
        self.eye = np.eye(m)
        self.k = 0
    def standard_normal(self,shape):
        m = len(self.eye)
        groups = shape[0]//m
        stop = self.k + groups*shape[1]
        x = self.eye[:,self.k:stop].reshape(m,groups,-1)
        self.k = stop
        return x.transpose(1,0,2).reshape(shape)

def extract(draws, locations):
    return np.stack([draws[int(e)][:,round(x/H),0] for e,x in locations], axis=1)

def analytical(net, loc, A):
    K0 = net.cov(loc)
    raw, std, meta = spectral(A)
    # One path for each independent innovation entering the sampler.
    m = len(A)+2*int(A.sum()/2)
    inputs = Basis(m)
    sampler = network.exact_graph_draw.make(net.edges,K,8)
    matrix = extract(sampler.draw(inputs,m),loc)
    assert inputs.k == m
    B = matrix.T @ matrix
    meta.update(innovations=m, model_std=net.std, spectral_std=std,
                rel_std_error=abs(net.std/std-1),
                basis_vs_kernel_max=np.max(abs(B/net.std**2-K0)),
                spectral_vs_kernel_max=np.max(abs(raw/std**2-K0)),
                spectral_vs_basis_max=np.max(abs(raw-B))/std**2,
                kernel_min_eigenvalue=np.linalg.eigvalsh(K0)[0])
    return K0, meta

def two_sided(cdf):
    return 2*np.minimum(cdf,1-cdf)

def compare(X,C):
    n,p = X.shape
    centered = X-X.mean(0)
    cov = centered.T@centered/(n-1)
    sd = np.sqrt(C.diagonal())
    sample_sd = np.sqrt(cov.diagonal())
    r = cov/np.outer(sample_sd,sample_sd)
    rho = C/np.outer(sd,sd)
    i,j = np.triu_indices(p,1)
    mean_z = X.mean(0)*np.sqrt(n)/sd
    var_ratio = (sample_sd/sd)**2
    p_mu = 2*norm.sf(abs(mean_z))
    p_var = two_sided(chi2.cdf((n-1)*var_ratio,n-1))
    # Given the first standardized coordinate vector, the second has a
    # Gaussian regression residual. Its centered correlation gives a
    # noncentral t with the known conditional noncentrality below.
    t = r[i,j]*np.sqrt((n-2)/(1-r[i,j]**2))
    delta = rho[i,j]*np.sqrt((n-1)*var_ratio[i]/(1-rho[i,j]**2))
    p_corr = two_sided(nct.cdf(t,n-2,delta))
    assert np.all(np.isfinite(p_corr))
    # Full joint test, including high-frequency contrasts. Under the model
    # these whitened means and Bartlett coordinates are jointly independent.
    Y = solve_triangular(np.linalg.cholesky(C),X.T,lower=True).T
    Y0 = Y-Y.mean(0)
    B = np.linalg.cholesky(Y0.T@Y0)
    q = np.r_[2*norm.sf(abs(Y.mean(0))*np.ones(p)*np.sqrt(n)),
              2*norm.sf(abs(B[j,i])),
              two_sided(chi2.cdf(B.diagonal()**2,n-1-np.arange(p)))]
    fisher = -2*np.log(q).sum()
    stats = dict(paths=n, nodes=p, pairs=len(i), max_abs_mean=np.max(abs(X.mean(0))),
                 max_abs_mean_z=np.max(abs(mean_z)),
                 max_abs_relative_var_error=np.max(abs(var_ratio-1)),
                 max_abs_corr_error=np.max(abs(r[i,j]-rho[i,j])),
                 rms_corr_error=np.sqrt(np.mean((r[i,j]-rho[i,j])**2)),
                 smallest_mean_p=p_mu.min(), smallest_variance_p=p_var.min(),
                 smallest_conditional_correlation_p=p_corr.min(),
                 fisher_chisq=fisher, fisher_df=2*len(q), fisher_p=chi2.sf(fisher,2*len(q)))
    details = dict(mean=X.mean(0), kernel_variance=sd**2, sample_variance=sample_sd**2,
                   mean_p=p_mu, variance_p=p_var, pair_indices=np.stack((i,j),axis=1),
                   kernel_corr=rho[i,j], sample_corr=r[i,j], conditional_corr_p=p_corr)
    return stats,details

def audit(name):
    net = network.Network(name,table=False)
    loc,A = lattice(net.edges)
    C, analytic = analytical(net,loc,A)
    lap(name+'.analytical')
    X = []
    mismatches = 0
    for j in range(128):
        coarse = net.sample(8,64,5,1,j)
        X.append(extract(coarse,loc))
        full = net.sample(512,64,5,1,j)
        mismatches += sum(np.count_nonzero(a!=b[:,::64,:]) for a,b in zip(coarse,full))
    lap(name+'.draw_and_check_nesting')
    empirical, details = compare(np.vstack(X),C)
    lap(name+'.compare')
    return dict(analytical=analytic, nesting_mismatched_jets_entries=mismatches,
                empirical=empirical, locations=loc, details=details)

def encode(v):
    return v.item() if isinstance(v,np.generic) else v.tolist()

def main():
    lap('imports')
    sources = {name:hashlib.sha256((BASE/name).read_bytes()).hexdigest() for name in
               ['protocol.md','network.py','exact_graph_draw.py','exact_graph_cov.py',
                'held_graph.json','run.py']}
    assert sources['held_graph.json'] == '272fbdd99272060e5fa561969d6be898e869d088f0f37f3c7cb67a253fd20987'
    assert K == network.KAPPA
    lap('source_hashes')
    out = {name:audit(name) for name in ('star','held')}
    m = sum(2*v['empirical']['nodes']+v['empirical']['pairs'] for v in out.values())
    pmin = min(p for v in out.values() for k,p in v['empirical'].items() if k.startswith('smallest_'))
    summary = dict(joint_local_tests=m, bonferroni_threshold=.05/m, min_raw_p=pmin,
                   bonferroni_min_p=min(1.,pmin*m), hashes=sources)
    doc = json.dumps(out,allow_nan=False,default=encode)
    lap('serialize')
    summary['seconds_cpu_wall'] = TIMES
    summary['total_seconds_cpu_wall'] = [last[i]-START[i] for i in (0,1)]
    report = json.dumps(summary,allow_nan=False,default=encode,indent=2)
    HERE.joinpath('records/network_prior_check.json').write_text('{"summary":'+report+',"graphs":'+doc+'}\n')
    print(report)
    for name,g in out.items():
        print(name,json.dumps({k:v for k,v in g.items() if k not in ('locations','details')},
                              default=encode,indent=2))

if __name__ == "__main__":
    main()
