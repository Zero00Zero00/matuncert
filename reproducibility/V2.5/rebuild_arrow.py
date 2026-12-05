#!/usr/bin/env python
"""Recreate the secondary four-contrast ARROW audit from the frozen donor changes."""
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
import json,sys
import numpy as np
import pandas as pd
data,out=map(Path,sys.argv[1:3])
out.mkdir(parents=True,exist_ok=True)
labels=['matched_CPM','matched_TMM','cross_SalmonCPM_authorTMM','cross_SalmonTMM_authorCPM']
pairs=[(2,0),(3,1),(2,1),(3,0)]
names=['author','author_TMM','Salmon','Salmon_TMM']
with ZipFile(data) as z:
    donor=z.read('donor_changes.tsv')
    from io import BytesIO
    d=pd.read_csv(BytesIO(donor),sep='\t')
    relevant={n:sha256(z.read(n)).hexdigest() for n in ('analysis_lock.json','analysis_lock_before_author_transfer_completed.json','donor_changes.tsv')}
    lock=json.loads(z.read('analysis_lock.json'))
x=d[names].to_numpy()
assert x.shape==(16,4)
SEED=21204
def summaries(y):
    return y.mean(axis=-2),y.std(axis=-2,ddof=1)
def bootstrap(y,seed,n):
    ix=np.random.default_rng(seed).integers(len(y),size=(n,len(y)))
    m,s=summaries(y[ix])
    assert np.isfinite(m).all() and np.isfinite(s).all() and np.all(np.abs(m)>0) and np.all(s>0)
    assert np.all(np.quantile(m,.025,axis=0)>0)
    return m,s
def ratios(m,s,t,a):
    without=(np.abs(m[...,a])/np.abs(m[...,t]))**2
    return without*(s[...,t]/s[...,a])**2,without
m,s=summaries(x)
u,v=bootstrap(x,SEED,10000)
# Draw-by-draw identity for the factorial interaction in the continuous pair-count target.
w=np.array([1,-1,-1,1])
lhs=(2*(np.log(v)-np.log(abs(u))))@w
rhs=2*(np.log(v)@w)-2*(np.log(abs(u))@w)
assert np.max(np.abs(lhs-rhs))<3e-15
results=[]
loo=[bootstrap(np.delete(x,j,axis=0),SEED+1+j,2000) for j in range(len(x))]
for name,(t,a) in zip(labels,pairs):
    o,c=ratios(m,s,t,a)
    draw_o,draw_c=ratios(u,v,t,a)
    lo,hi=np.quantile(draw_o,[.025,.975])
    cl,ch=np.quantile(draw_c,[.025,.975])
    maxima=[np.quantile(ratios(lm,ls,t,a)[0],.975) for lm,ls in loo]
    results.append(dict(label=name,n_pairs=len(x),target=names[t],source=names[a],estimate=o,low=lo,high=hi,
            common_estimate=c,common_low=cl,common_high=ch,max_loo_upper=max(maxima),
            source_mean=m[a],source_sd=s[a],target_mean=m[t],target_sd=s[t],
            decision='Supported' if hi<1.25 else ('Exceeds' if lo>1.25 else 'Indeterminate'),
            provenance='Post-lock reverse mix' if name==labels[-1] else 'Original contrast, secondary strict upper-cap interpretation'))
res=pd.DataFrame(results)
res.to_csv(out/'ARROW_secondary_planning_replay.tsv',sep='\t',index=False,float_format='%.12g')
res_loo=pd.DataFrame([(d.iloc[j].donor,label,SEED+1+j,np.quantile(ratios(lm,ls,t,a)[0],.975))
                        for j,(lm,ls) in enumerate(loo) for label,(t,a) in zip(labels,pairs)],
                     columns=['omitted_donor','label','seed','upper95'])
res_loo.to_csv(out/'ARROW_secondary_LOO.tsv',sep='\t',index=False,float_format='%.12g')
config=dict(draws=10000,seed=SEED,loo_draws=2000,loo_seed_formula='21205 + zero-based donor-row index',
            invalid_draws=0,locks_and_inputs_sha256=relevant,original_freeze_utc=lock['frozen_utc'],
            factorial_draw_identity_max_error=float(np.max(np.abs(lhs-rhs))),
            primary_lock='Lower confidence limit for exceeding 1.25.',current='Secondary strict upper-cap audit; reverse mix after lock.')
(out/'ARROW_secondary_receipt.json').write_text(json.dumps(config,indent=2)+'\n')
print(res.to_string(index=False))

