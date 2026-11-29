"""SNP-decile and fixed 1-Mb physical-block sensitivity, not reference-panel LD.
All inference is non-MHC. BH is within trait/model across all 24 clusters.
"""
import csv, gzip, json
from pathlib import Path
from collections import defaultdict
import numpy as np
P=Path(__file__).resolve().parents[1]; O=P/'results/phase2_pillar2'; O.mkdir(exist_ok=True)
B=10000; SEED=20261129
with (P/'results/phase2_pillar1/GSE285983_24cluster_counts.csv').open() as f:
    r=csv.reader(f); clusters=next(r)[1:]; raw={x[0]:list(map(float,x[1:])) for x in r if sum(map(float,x[1:]))>=50}
a=np.array(list(raw.values())); cpm=a/np.maximum(a.sum(axis=0),1)*1e6
spec={g:v/v.sum() for g,v in zip(raw,cpm) if v.sum()>1}
cache=P/'data/processed/FinnGen_gene_block_scan_v2.json'
def scan(name):
    ns=defaultdict(int); mp={}; lead={}; blocks={}; block_ns=defaultdict(int)
    with gzip.open(P/f'data/raw/FinnGen_R12/finngen_R12_{name}.gz','rt') as f:
        hdr=next(f).strip().split('\t'); ix={k:hdr.index(k) for k in ['#chrom','pos','pval','nearest_genes']}
        for line in f:
            v=line.rstrip('\n').split('\t'); ch=v[ix['#chrom']]; pos=int(v[ix['pos']]); pv=float(v[ix['pval']])
            if ch=='6' and 25000000<=pos<=35000000: continue
            key=f'{ch}:{pos//1000000}'; block_ns[key]+=1
            mapped=[g.strip() for g in v[ix['nearest_genes']].split(',') if g.strip() in spec]
            for g in mapped:
                ns[g]+=1
                if pv<mp.get(g,2): mp[g]=pv; lead[g]=[ch,pos,key]
            # A strict GWS locus is represented by its single most significant
            # variant; lexical tie-breaking prevents a comma-list counting twice.
            if mapped and (key not in blocks or pv<blocks[key][0]): blocks[key]=[pv,sorted(mapped)[0]]
    return dict(ns=ns,mp=mp,lead=lead,blocks=blocks,block_ns=block_ns)
if cache.exists(): dat=json.loads(cache.read_text())
else:
    dat={}
    for tr,nm in [('CTS','G6_CARPTU'),('DPN','DM_NEUROPATHY')]:
        print('Scanning',tr,flush=True); dat[tr]=scan(nm)
    cache.write_text(json.dumps(dat))
def bh(p):
    order=np.argsort(p); q=np.empty(len(p)); q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]); return q

def enrich(values, sizes, chosen, trait, model, threshold):
    keys=sorted(values,key=lambda k:(sizes[k],k)); n=len(keys)
    dec={k:min(9,10*i//n) for i,k in enumerate(keys)}
    pools={d:np.array([values[k] for k in keys if dec[k]==d]) for d in range(10)}
    cnt={d:sum(dec[k]==d for k in chosen) for d in range(10)}
    if not chosen:
        return [dict(cluster=c,trait=trait,model=model,threshold=threshold,n_risk_genes=0,n_units=0,obs_mean_spec='',null_mean_spec='',z_score='',p_emp='',bh_q='',B=B,seed=SEED,status='no_selected_units') for c in clusters]
    obs=np.mean([values[k] for k in chosen],axis=0); null=np.zeros((B,len(clusters))); rng=np.random.default_rng(SEED)
    for b in range(B):
        for d,num in cnt.items():
            if num: null[b]+=pools[d][rng.choice(len(pools[d]),num,replace=False)].sum(axis=0)
    null/=len(chosen); mu=null.mean(axis=0); z=(obs-mu)/np.maximum(null.std(axis=0,ddof=1),1e-12)
    p=(1+(null>=obs).sum(axis=0))/(B+1); q=bh(p)
    print(trait,model,threshold,'n=',len(chosen),'significant=',[c for c,v in zip(clusters,q) if v<=.05],flush=True)
    return [dict(cluster=c,trait=trait,model=model,threshold=threshold,n_risk_genes=len(chosen),n_units=len(chosen),obs_mean_spec=obs[j],null_mean_spec=mu[j],z_score=z[j],p_emp=p[j],bh_q=q[j],B=B,seed=SEED,status='ok') for j,c in enumerate(clusters)]
main=[]; sensitivity=[]
for tr,d in dat.items():
    ns=d['ns']; mp=d['mp']; lead=d['lead']; values={g:spec[g] for g in ns}
    padj={g:min(1,mp[g]*max(1,ns[g]/20)) for g in ns}
    # Keep original asymmetric model explicitly as background, now 10k.
    old=.005 if tr=='CTS' else .05
    rows=enrich(values,ns,[g for g in ns if padj[g]<old],tr+'_noMHC_lenMatched','SNP_decile','legacy_'+str(old)); main+=rows
    bv=defaultdict(list); bs=defaultdict(int)
    for g in ns: bv[lead[g][2]].append(spec[g]); bs[lead[g][2]]=d['block_ns'][lead[g][2]]
    block_values={k:np.mean(v,axis=0) for k,v in bv.items()}
    sets={'p_adj_lt_0.005':[g for g in ns if padj[g]<.005], 'Top500':sorted(ns,key=lambda g:(padj[g],g))[:500]}
    for th,chosen in sets.items():
        sensitivity+=enrich(values,ns,chosen,tr,'SNP_decile',th)
        sensitivity+=enrich(block_values,bs,sorted({lead[g][2] for g in chosen}),tr,'physical_1Mb_block_mean',th)
    # GWS: one lead gene per fixed 1-Mb physical block; null lead genes
    # defined identically for every background block and SNP-count matched.
    lv={k:spec[v[1]] for k,v in d['blocks'].items()}; ls={k:d['block_ns'][k] for k in lv}
    selected=[k for k,v in d['blocks'].items() if v[0]<5e-8]
    sensitivity+=enrich(lv,ls,selected,tr,'physical_1Mb_GWS_lead','GWS_lt_5e-8')
def write(name,rows):
    with (O/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
write('Pillar2_24cluster_GWAS_enrichment_LENGTH_CORRECTED.csv',main)
write('Pillar2_24cluster_GWAS_enrichment_LD_BLOCK_SENSITIVITY.csv',sensitivity)
