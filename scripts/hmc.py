import numpy as np
class HLogit:
    """y ~ Bernoulli(logit^-1(a + X b + sST*zST[st] + sC*zC[c])); non-centred random intercepts.
    priors: a~N(0,3^2), b~N(0,1.5^2), z~N(0,1), sigma~HalfNormal(1) (sampled on log scale)."""
    def __init__(s,y,X,st,c):
        s.y=y.astype(float);s.X=np.asarray(X,float).reshape(len(y),-1);s.st=st;s.c=c
        s.nS=st.max()+1;s.nC=c.max()+1;s.p=s.X.shape[1]
        s.d=1+s.p+s.nS+s.nC+2
    def unpack(s,q):
        a=q[0];b=q[1:1+s.p];zs=q[1+s.p:1+s.p+s.nS];zc=q[1+s.p+s.nS:1+s.p+s.nS+s.nC];ls,lc=q[-2],q[-1]
        return a,b,zs,zc,ls,lc
    def logp_grad(s,q):
        a,b,zs,zc,ls,lc=s.unpack(q);ss,sc=np.exp(ls),np.exp(lc)
        eta=a+s.X@b+ss*zs[s.st]+sc*zc[s.c]
        ll=(s.y*eta-np.logaddexp(0,eta)).sum()
        r=s.y-1/(1+np.exp(-eta))
        lp=ll-0.5*(a/3)**2-0.5*((b/1.5)**2).sum()-0.5*(zs**2).sum()-0.5*(zc**2).sum()-0.5*ss**2-0.5*sc**2+ls+lc
        g=np.zeros_like(q)
        g[0]=r.sum()-a/9
        g[1:1+s.p]=s.X.T@r-b/2.25
        g[1+s.p:1+s.p+s.nS]=ss*np.bincount(s.st,r,s.nS)-zs
        g[1+s.p+s.nS:1+s.p+s.nS+s.nC]=sc*np.bincount(s.c,r,s.nC)-zc
        g[-2]=ss*(r*zs[s.st]).sum()-ss**2+1
        g[-1]=sc*(r*zc[s.c]).sum()-sc**2+1
        return lp,g
def hmc(m,nwarm=800,ndraw=800,seed=0,L=20,target=.8):
    rng=np.random.default_rng(seed);q=rng.normal(0,.1,m.d);q[-2:]=np.log(.5)
    lp,g=m.logp_grad(q);eps=.05;inv=np.ones(m.d)
    def reset(e):
        return dict(mu=np.log(10*e),H=0.,xb=0.,w=0)
    da=reset(eps);buf=[];draws=[];acc=[]
    for it in range(nwarm+ndraw):
        p=rng.normal(0,1,m.d)*np.sqrt(1/inv)
        Lj=max(4,int(L*rng.uniform(.8,1.2)))
        qn=q.copy();pn=p+.5*eps*g;lpn,gn=lp,g;ok=True
        for k in range(Lj):
            qn=qn+eps*inv*pn
            lpn,gn=m.logp_grad(qn)
            if not np.isfinite(lpn):ok=False;break
            pn=pn+(eps if k<Lj-1 else .5*eps)*gn
        if ok:
            a=min(1.,float(np.exp(min(0.,(-lp+.5*(p**2*inv).sum())-(-lpn+.5*(pn**2*inv).sum())))))
        else:a=0.
        if rng.uniform()<a:q,lp,g=qn,lpn,gn
        if it<nwarm:
            da['w']+=1;w=da['w'];da['H']=(1-1/(w+10))*da['H']+(target-a)/(w+10)
            lx=da['mu']-np.sqrt(w)/.05*da['H'];e_=w**-.75;da['xb']=e_*lx+(1-e_)*da['xb'];eps=np.exp(lx)
            if it>=150:buf.append(q.copy())
            if it in(300,500,650):
                v=np.var(buf,axis=0);n=len(buf);inv=np.clip((n/(n+5))*v+1e-3*5/(n+5),1e-4,1e2)
                buf=[];eps=np.exp(da['xb']) if False else eps;da=reset(eps)
                lp,g=m.logp_grad(q)
            if it==nwarm-1:eps=np.exp(da['xb'])
        else:
            draws.append(q.copy());acc.append(a)
    return np.array(draws),np.mean(acc),eps
def rhat_ess(ch):
    # ch: (chains, draws) ; split-Rhat and bulk ESS (Geyer initial positive sequence)
    m,n=ch.shape;h=n//2;sp=np.vstack([ch[:,:h],ch[:,h:2*h]]);M,N=sp.shape
    W=sp.var(axis=1,ddof=1).mean();B=N*sp.mean(axis=1).var(ddof=1);vh=(N-1)/N*W+B/N;R=np.sqrt(vh/W) if W>0 else np.nan
    x=ch-ch.mean(axis=1,keepdims=True);f=np.fft.rfft(x,n=2*n,axis=1);ac=np.fft.irfft(f*np.conj(f),axis=1)[:,:n]/n;ac=ac.mean(axis=0)
    var=W*(n-1)/n+B/n*1.0;rho=1-(W-ac*0)/var if False else None
    rho=1-(W*(n-1)/n-ac)/var if var>0 else np.zeros(n)
    s=0;
    for t in range(1,n-1,2):
        P=rho[t]+rho[t+1]
        if P<0:break
        s+=P
    tau=-1+2*(rho[0]+s) if False else 1+2*rho[1:t].sum() if t>1 else 1
    return R,m*n/max(tau,1.0)
