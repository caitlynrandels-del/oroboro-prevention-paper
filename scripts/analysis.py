"""Statistical post-processing for the manuscript (reads simulation outputs; no new simulations)."""
import json, math, numpy as np, pandas as pd
D = "/workspace/oroboro-prevention-sim/data/"; O = "/workspace/oroboro-prevention-paper/analysis/"
LEV = ["shed_mult","circ_clear_mult","dorm_clear_mult","dorm_maintenance","organ_perm_scale","pref_perm_scale","valuation_threshold","colonization_barrier"]
NEU = dict(shed_mult=1.0,circ_clear_mult=1.0,dorm_clear_mult=1.0,dorm_maintenance=0.0,organ_perm_scale=1.0,pref_perm_scale=1.0,valuation_threshold=0.65,colonization_barrier=0.0)
def wilson(x,n,z=1.96):
    p=x/n; den=1+z*z/n; c=p+z*z/(2*n); h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n)); return (c-h)/den,(c+h)/den
cols=["cancer","k","dorm_alive","overt","overt_preferred","overt_other","circ_alive","shed","cleared","condition","start_month"]+LEV
raws=[]
for f in ["raw_00_baseline","raw_01_single_lever","raw_02_fine_tipping","raw_04_pairs"]:
    r=pd.read_csv(D+f+".csv",usecols=lambda c:c in cols+["experiment"]); raws.append(r)
R=pd.concat(raws); R["elim"]=((R.overt==0)&(R.dorm_alive==0)).astype(int)
def key(row): return tuple(round(float(row[l]),4) for l in LEV)
R["key"]=list(zip(*[R[l].round(4) for l in LEV]))
R=R.drop_duplicates(subset=["key","cancer","k"])
groups={k:g.set_index(["cancer","k"]).sort_index() for k,g in R.groupby("key")}
base_key=tuple(round(NEU[l],4) for l in LEV)
B=groups[base_key]; idx=B.index; n=len(idx)
print("baseline runs",n)
def setting(**kw):
    d=dict(NEU); d.update(kw); return tuple(round(float(d[l]),4) for l in LEV)
# ---------- Wilson CIs for single-lever dose response (P eliminated, P overt) ----------
rows=[]
for k,g in groups.items():
    diff=[l for l,v in zip(LEV,k) if abs(v-round(NEU[l],4))>1e-9]
    if len(diff)>1: continue
    lv=diff[0] if diff else "baseline"; val=k[LEV.index(lv)] if diff else None
    m=len(g); xe=int(g.elim.sum()); xo=int((g.overt>0).sum()); xd=int((g.dorm_alive>0).sum())
    lo,hi=wilson(xe,m); olo,ohi=wilson(xo,m)
    rows.append(dict(lever=lv,value=val,runs=m,p_elim=xe/m,p_elim_lo=lo,p_elim_hi=hi,p_overt=xo/m,p_overt_lo=olo,p_overt_hi=ohi,
        p_dorm_any=xd/m,dorm_mean=g.dorm_alive.mean(),dorm_sem=g.dorm_alive.std()/math.sqrt(m),overt_mean=g.overt.mean(),
        overt_pref=g.overt_preferred.mean(),overt_other=g.overt_other.mean(),circ_mean=g.circ_alive.mean()))
S=pd.DataFrame(rows).sort_values(["lever","value"]); S.to_csv(O+"single_lever_with_CI.csv",index=False)
# per-cancer per-lever with CIs
pc=[]
for k,g in groups.items():
    diff=[l for l,v in zip(LEV,k) if abs(v-round(NEU[l],4))>1e-9]
    if len(diff)>1: continue
    lv=diff[0] if diff else "baseline"; val=k[LEV.index(lv)] if diff else None
    for c,gc in g.groupby(level=0):
        m=len(gc); xe=int(gc.elim.sum()); lo,hi=wilson(xe,m); xo=int((gc.overt>0).sum()); olo,ohi=wilson(xo,m)
        pc.append(dict(lever=lv,value=val,cancer=c,runs=m,p_elim=xe/m,lo=lo,hi=hi,p_overt=xo/m,p_overt_lo=olo,p_overt_hi=ohi,dorm_mean=gc.dorm_alive.mean(),overt_mean=gc.overt.mean(),
            pref_share=(gc.overt_preferred.sum()/gc.overt.sum()) if gc.overt.sum() else np.nan))
PC=pd.DataFrame(pc).sort_values(["lever","value","cancer"]); PC.to_csv(O+"per_cancer_with_CI.csv",index=False)
# ---------- Bliss interaction with paired stratified bootstrap ----------
MS={"shed_mult":(0.5,0.25),"circ_clear_mult":(1.3,1.65),"dorm_clear_mult":(5,20),"dorm_maintenance":(0.5,0.9),
    "organ_perm_scale":(0.6,0.4),"colonization_barrier":(0.2,0.5),"valuation_threshold":(0.75,0.85),"pref_perm_scale":(0.5,0.3)}
rng=np.random.default_rng(20261124); NB=2000
cancers=sorted(set(idx.get_level_values(0))); per=n//len(cancers)
# bootstrap indices: resample seeds within cancer, same draw for all conditions (common random numbers)
pos={c:np.where(idx.get_level_values(0)==c)[0] for c in cancers}
BI=np.stack([np.concatenate([rng.choice(pos[c],size=len(pos[c]),replace=True) for c in cancers]) for _ in range(NB)])
bl=[]
import itertools
for a,b in itertools.combinations(MS,2):
    for ia,ib in ((0,0),(1,1),(0,1),(1,0)):
        va,vb=MS[a][ia],MS[b][ib]
        ka,kb,kab=setting(**{a:va}),setting(**{b:vb}),setting(**{a:va,b:vb})
        if ka not in groups or kb not in groups or kab not in groups: continue
        GA,GB,GAB=[groups[x].reindex(idx) for x in (ka,kb,kab)]
        d0,da,db,dab=[x.dorm_alive.to_numpy(float) for x in (B,GA,GB,GAB)]
        ea,eb,eab=[x.elim.to_numpy(float) for x in (GA,GB,GAB)]
        def stats(ii):
            m0,ma,mb,mab=d0[ii].mean(),da[ii].mean(),db[ii].mean(),dab[ii].mean()
            exp=ma*mb/m0; ratio=mab/exp if exp>0 else np.nan
            pa,pb,pab=ea[ii].mean(),eb[ii].mean(),eab[ii].mean()
            # Bliss on non-elimination: expected P(not eliminated) = (1-pa)(1-pb)
            excess=pab-(1-(1-pa)*(1-pb))
            return ratio,excess
        r0,e0=stats(np.arange(n))
        bs=np.array([stats(ii) for ii in BI])
        rr=bs[:,0][np.isfinite(bs[:,0])]
        bl.append(dict(lever_a=a,value_a=va,lever_b=b,value_b=vb,setting=("moderate" if (ia,ib)==(0,0) else "strong" if (ia,ib)==(1,1) else "mixed"),
            reservoir_obs=dab.mean(),reservoir_bliss_exp=da.mean()*db.mean()/d0.mean(),bliss_ratio=r0,
            ratio_lo=np.percentile(rr,2.5) if len(rr) else np.nan,ratio_hi=np.percentile(rr,97.5) if len(rr) else np.nan,
            p_elim_a=ea.mean(),p_elim_b=eb.mean(),p_elim_ab=eab.mean(),p_elim_bliss_exp=1-(1-ea.mean())*(1-eb.mean()),
            elim_excess=e0,excess_lo=np.percentile(bs[:,1],2.5),excess_hi=np.percentile(bs[:,1],97.5)))
BL=pd.DataFrame(bl); BL.to_csv(O+"bliss_interactions.csv",index=False)
print(BL.sort_values("bliss_ratio")[["lever_a","value_a","lever_b","value_b","bliss_ratio","ratio_lo","ratio_hi","elim_excess","excess_lo","excess_hi"]].to_string())
print("median ratio",BL.bliss_ratio.median(), "n pairs",len(BL))
sig_syn=((BL.ratio_hi<1)).sum(); sig_ant=((BL.ratio_lo>1)).sum(); print("ratio CI<1:",sig_syn,"ratio CI>1:",sig_ant)
