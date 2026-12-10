"""Step 3. Within-ST and between-ST effects (Mundlak decomposition): trait value and its ST mean as two predictors.
Reads derived/amr_outcomes.csv and derived/traits.csv. Writes results/bayes_mundlak.csv."""
import numpy as np,pandas as pd,sys,os,argparse
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));from hmc import *
ap=argparse.ArgumentParser();ap.add_argument('--root',default=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'));args=ap.parse_args()
S=os.path.abspath(args.root);os.makedirs(f'{S}/results',exist_ok=True)
a=pd.read_csv(f'{S}/derived/amr_outcomes.csv',index_col=0);t=pd.read_csv(f'{S}/derived/traits.csv',index_col=0).loc[a.index]
st=pd.factorize(a.ST_pasteur.astype(str))[0];co=pd.factorize(a.CountryName)[0];yr=((a.Year-a.Year.mean())/5).values
rows=[]
for outc in ['carb','OXA23']:
    y=a[outc].values
    for tr in t.columns:
        x=t[tr].values.astype(float);xm=pd.Series(x).groupby(st).transform('mean').values
        # within-ST variation: STs with mixed trait status
        mixed=pd.Series(x).groupby(st).agg(lambda v:0<v.mean()<1);nmix=int(mixed.sum());nin=int(pd.Series(st).isin(mixed[mixed].index).sum())
        X=np.c_[x,xm,yr];m=HLogit(y,X,st,co);D=[hmc(m,seed=200+i) for i in range(4)];Q=np.array([d[0] for d in D])
        for k,lab in [(1,'within-ST'),(2,'between-ST')]:
            v=Q[:,:,k];r,e=rhat_ess(v)
            rows.append(dict(outcome=outc,trait=tr,component=lab,OR=np.exp(np.median(v)),OR_lo=np.exp(np.quantile(v,.025)),OR_hi=np.exp(np.quantile(v,.975)),P_gt0=(v>0).mean(),Rhat=r,ESS=e,n_mixed_ST=nmix,n_genomes_in_mixed_ST=nin))
        w=rows[-2];print(outc,tr[:26].ljust(26),'within OR %.2f [%.2f,%.2f] P>0 %.2f | mixedST %d (n=%d) | between OR %.2f [%.2f,%.2f]'%(w['OR'],w['OR_lo'],w['OR_hi'],w['P_gt0'],nmix,nin,rows[-1]['OR'],rows[-1]['OR_lo'],rows[-1]['OR_hi']),flush=True)
pd.DataFrame(rows).to_csv(f'{S}/results/bayes_mundlak.csv',index=False)
