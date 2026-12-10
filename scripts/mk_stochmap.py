"""Continuous-time Markov (Mk) ancestral-state reconstruction and stochastic mapping on the dated tree."""
import numpy as np, pandas as pd
from scipy.linalg import expm
from scipy.optimize import minimize
from scipy.stats import poisson
from anc_tree import load

class T:
    def __init__(s, treefile, R0=1970.531):
        nodes, root, order, tips, ints, depth = load(treefile)
        s.nodes, s.root, s.order = nodes, root, order
        idx = {u: i for i, u in enumerate(order)}
        s.n = len(order)
        s.par = np.array([idx[nodes[u]['par']] if nodes[u]['par'] is not None else -1 for u in order])
        s.bl = np.array([nodes[u]['len'] or 0. for u in order])
        s.ch = [[idx[c] for c in nodes[u]['ch']] for u in order]
        s.tip = np.array([len(nodes[u]['ch']) == 0 for u in order])
        s.name = [nodes[u]['name'] for u in order]
        s.time = np.array([R0 + depth[u] for u in order])
        s.post = np.arange(s.n)[::-1]  # reverse preorder = children before parents

def tipmat(t, states, K):
    """states: dict name->int or None. returns (n,K) partial likelihood init"""
    L = np.ones((t.n, K))
    for i in range(t.n):
        if t.tip[i]:
            v = states.get(t.name[i], None)
            if v is not None:
                L[i] = 0; L[i, v] = 1
    return L

def Pmats(t, Q):
    w, V = np.linalg.eig(Q); Vi = np.linalg.inv(V)
    out = np.empty((t.n, Q.shape[0], Q.shape[0]))
    for i in range(t.n):
        out[i] = np.real(expm(Q * t.bl[i]))
    return out

def loglik(t, Q, L0, pi=None, want=False):
    K = Q.shape[0]; P = Pmats(t, Q)
    L = L0.copy(); sc = np.zeros(t.n)
    for i in t.post:
        if not t.tip[i]:
            v = np.ones(K)
            for c in t.ch[i]:
                v = v * (P[c] @ L[c])
            s = v.sum(); sc[i] = np.log(s); L[i] = v / s
    pi = np.ones(K) / K if pi is None else pi
    r = t.n and 0
    root = [i for i in range(t.n) if t.par[i] < 0][0]
    ll = np.log((pi * L[root]).sum()) + sc.sum()
    return (ll, L, P, root, pi) if want else ll

def Qbin(a, b):
    return np.array([[-a, a], [b, -b]])

def Qer(q, K):
    Q = np.full((K, K), q); np.fill_diagonal(Q, 0); np.fill_diagonal(Q, -Q.sum(1)); return Q

def fit_bin(t, L0, pi=None):
    f = lambda p: -loglik(t, Qbin(np.exp(p[0]), np.exp(p[1])), L0, pi=pi)
    best = None
    for x0 in ([-4, -4], [-3, -1], [-5, -2]):
        r = minimize(f, x0, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-6))
        if best is None or r.fun < best.fun: best = r
    return np.exp(best.x), -best.fun

def fit_er(t, L0, K, pi=None):
    f = lambda p: -loglik(t, Qer(np.exp(p[0]), K), L0, pi=pi)
    r = minimize(f, [-4], method='Nelder-Mead')
    return np.exp(r.x[0]), -r.fun

def sample_states(t, Q, L0, rng, L=None, P=None, root=None, pi=None):
    ll, L, P, root, pi = loglik(t, Q, L0, want=True)
    K = Q.shape[0]; S = np.zeros(t.n, int)
    p = pi * L[root]; S[root] = rng.choice(K, p=p / p.sum())
    for i in t.order_pre if hasattr(t, 'order_pre') else range(t.n):
        if t.par[i] >= 0:
            a = S[t.par[i]]
            p = P[i][a] * L[i]; p = p / p.sum()
            S[i] = rng.choice(K, p=p)
    return S, P

def make_unif(Q, nmax=60):
    lam = max(-np.diag(Q)) * 1.05 + 1e-12
    R = np.eye(Q.shape[0]) + Q / lam
    Rn = [np.eye(Q.shape[0])]
    for _ in range(nmax): Rn.append(Rn[-1] @ R)
    return lam, R, Rn

def bridge(a, b, tl, lam, R, Rn, rng):
    """events on a branch of length tl from state a to b: list of (frac, from, to)"""
    nmax = len(Rn) - 1
    ns = np.arange(nmax + 1)
    w = poisson.pmf(ns, lam * tl) * np.array([Rn[n][a, b] for n in ns])
    if w.sum() <= 0: return []
    n = rng.choice(nmax + 1, p=w / w.sum())
    if n == 0: return []
    path = [a]
    for k in range(1, n + 1):
        p = R[path[-1]] * Rn[n - k][:, b]; p = p / p.sum()
        path.append(rng.choice(len(p), p=p))
    fr = np.sort(rng.uniform(0, 1, n))
    ev = []
    for k in range(n):
        if path[k + 1] != path[k]:
            ev.append((fr[k], path[k], path[k + 1]))
    return ev

def stochmap(t, Q, L0, nsim, seed=1, pi=None):
    rng = np.random.default_rng(seed)
    ll, L, P, root, pi = loglik(t, Q, L0, pi=pi, want=True)
    K = Q.shape[0]
    lam, R, Rn = make_unif(Q)
    # preorder index order: nodes were stored in preorder, so parents precede children
    out = []; states = np.zeros((nsim, t.n), int)
    for s in range(nsim):
        S = np.zeros(t.n, int)
        p = pi * L[root]; S[root] = rng.choice(K, p=p / p.sum())
        evs = []
        for i in range(t.n):
            if t.par[i] < 0: continue
            a = S[t.par[i]]
            p = P[i][a] * L[i]; p = p / p.sum()
            S[i] = rng.choice(K, p=p)
            for fr, x, y in bridge(a, S[i], t.bl[i], lam, R, Rn, rng):
                tm = t.time[t.par[i]] + fr * t.bl[i]
                evs.append((i, tm, x, y))
        states[s] = S; out.append(evs)
    # marginal posteriors via up-down are not needed; use sampled node states as posterior
    return states, out
