"""Step 2. Hierarchical Bayesian logistic models (Table 3, Figure 2, Table B1).

Reads derived/amr_outcomes.csv and derived/traits.csv (made by prepare_inputs.py).
Writes results/bayes_results.csv and results/bayes_out.pkl.
Model: outcome ~ trait + year(per 5 y) + random intercepts for Pasteur ST and country; HMC written for this study (hmc.py).
usage: python scripts/bayes_models.py [--root .]
"""
import numpy as np,pandas as pd,sys,os,pickle,time,argparse
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));from hmc import *
ap=argparse.ArgumentParser();ap.add_argument('--root',default=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'));args=ap.parse_args()
S=os.path.abspath(args.root);os.makedirs(f'{S}/results',exist_ok=True)
a=pd.read_csv(f'{S}/derived/amr_outcomes.csv',index_col=0);t=pd.read_csv(f'{S}/derived/traits.csv',index_col=0).loc[a.index]
print(a[['ST_pasteur','CountryName','Year']].isna().sum().to_dict())
a['ST']=a.ST_pasteur.astype(str);st=pd.factorize(a.ST)[0];co=pd.factorize(a.CountryName)[0]
yr=((a.Year-a.Year.mean())/5).values  # per 5 years
print('nST',st.max()+1,'nCountry',co.max()+1)
def fit(y,X,nch=4,seed=0):
    m=HLogit(y,X,st,co);D=[hmc(m,seed=seed+i) for i in range(nch)];Q=np.array([d[0] for d in D])
    return Q,np.mean([d[1] for d in D])
def summ(Q,k):
    v=Q[:,:,k];r,e=rhat_ess(v);return v.ravel(),r,e
def row(name,Q,k):
    v,r,e=summ(Q,k);return dict(model=name,beta=np.median(v),lo=np.quantile(v,.025),hi=np.quantile(v,.975),OR=np.exp(np.median(v)),OR_lo=np.exp(np.quantile(v,.025)),OR_hi=np.exp(np.quantile(v,.975)),P_gt0=(v>0).mean(),Rhat=r,ESS=e)
out={};rows=[]
# Model 0/1: carb ~ year + RE
for outc in ['carb','OXA23']:
    y=a[outc].values
    t0=time.time();Q,ac=fit(y,yr[:,None]);out[f'M1_{outc}']=Q
    rows.append({**row(f'{outc} ~ year(per 5y) | ST+country',Q,1),'outcome':outc,'trait':'year (per 5 y)','adj':'ST+country'})
    sS=np.exp(Q[:,:,-2]).ravel();sC=np.exp(Q[:,:,-1]).ravel();pi2=np.pi**2/3
    icc_st=sS**2/(sS**2+sC**2+pi2);icc_c=sC**2/(sS**2+sC**2+pi2)
    print(outc,'M1 acc %.2f %.0fs'%(ac,time.time()-t0),'sigma_ST %.2f [%.2f,%.2f]'%(np.median(sS),*np.quantile(sS,[.025,.975])),'sigma_C %.2f [%.2f,%.2f]'%(np.median(sC),*np.quantile(sC,[.025,.975])),
          'ICC_ST %.2f [%.2f,%.2f]'%(np.median(icc_st),*np.quantile(icc_st,[.025,.975])),'ICC_C %.2f [%.2f,%.2f]'%(np.median(icc_c),*np.quantile(icc_c,[.025,.975])),
          'Rhat sST %.3f ESS %.0f'%rhat_ess(Q[:,:,-2]))
    out[f'var_{outc}']=dict(sS=sS,sC=sC,icc_st=icc_st,icc_c=icc_c)
# Trait forest: outcome ~ trait + year + RE(ST,country), plus fixed-only (no RE) reference via sigma fixed tiny? -> use RE-free 'crude' by single-level model with 1 group
one=np.zeros(len(a),int)
def fit_crude(y,X):
    m=HLogit(y,X,one,one);D=[hmc(m,seed=10+i,nwarm=500,ndraw=500) for i in range(2)];return np.array([d[0] for d in D])
for outc in ['carb','OXA23']:
    y=a[outc].values
    for tr in t.columns:
        x=t[tr].values.astype(float);X=np.c_[x,yr]
        Q,ac=fit(y,X,nch=4,seed=100);out[f'F_{outc}_{tr}']=Q
        Qc=fit_crude(y,X)
        r1=row('',Q,1);r0=row('',Qc,1)
        rows.append({**r1,'outcome':outc,'trait':tr,'adj':'ST+country+year','n_trait':int(x.sum()),'acc':ac})
        rows.append({**r0,'outcome':outc,'trait':tr,'adj':'crude (year only)','n_trait':int(x.sum())})
        print(outc,tr[:28].ljust(28),'adj OR %.2f [%.2f,%.2f] P>0 %.2f Rhat %.3f ESS %.0f | crude OR %.2f'%(r1['OR'],r1['OR_lo'],r1['OR_hi'],r1['P_gt0'],r1['Rhat'],r1['ESS'],r0['OR']),flush=True)
pd.DataFrame(rows).to_csv(f'{S}/results/bayes_results.csv',index=False)
pickle.dump({k:v for k,v in out.items() if k.startswith('var') or k.startswith('M1')},open(f'{S}/results/bayes_out.pkl','wb'))
