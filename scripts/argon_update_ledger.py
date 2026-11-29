"""Canonical eight-column ledger writer using exported results only."""
import csv
from pathlib import Path
P=Path(__file__).resolve().parents[1];R=P/'records/argon-execution-20261129'
def read(path):
    with (P/path).open() as f:return list(csv.DictReader(f))
with (R/'baseline/claim-evidence-ledger.csv').open() as f:
    rr=csv.reader(f);header=next(rr);raw=list(rr)
rows=[]
for x in raw:
    # Baseline unquoted commas occur only in the claim statement. The last
    # six fields are intact (including quoted evidence containing commas).
    fixed=[x[0],','.join(x[1:len(x)-6]),*x[-6:]]
    assert len(fixed)==8
    rows.append(dict(zip(header,fixed)))
by={x['claim_id']:x for x in rows}
root=str(P)
by['CLM-01']['claim_statement']='Chronic focal nerve compression is associated with transcriptional remodeling in human peripheral nerves'
p=read('results/phase2_upgrade95/GSE285983_center_age_and_10k_perm_audit.csv')
main=[r for r in p if r['analysis']=='all37_sex_stratified_10000']
num={r['metric']:r for r in main}
sens=[r for r in p if r['analysis'] in ['sex_center','sex_center_age']]
by['CLM-02']['evidence_summary']='; '.join([f"Sex-stratified 10,000 donor permutations: {k}={float(v['observed']):.6g}, p={float(v['p_perm']):.6g}, family BH q={float(v['q_BH']):.6g}" for k,v in num.items()]+[f"{r['analysis']} full-rank {r['design_rank']}/{r['design_columns']}: rho vs primary={float(r['rho_vs_primary']):.6g}, rho vs GSE250152={float(r['rho_vs_GSE250152']):.6g}" for r in sens])
by['CLM-02']['source_csv_or_script']+='; '+root+'/results/phase2_upgrade95/GSE285983_center_age_and_10k_perm_audit.csv'
by['CLM-02']['key_limitation']='Only four controls; all from Essen. Center and age adjustment attenuate cross-cohort concordance; sex-stratified permutation is primary-model sensitivity and does not resolve center confounding. Essen has only 12 exact sex-restricted assignments.'
by['CLM-02']['evidence_strength']='Moderate; sensitivity-dependent cross-cohort association'
bs=read('results/phase2_pillar2/Pillar2_24cluster_GWAS_enrichment_LD_BLOCK_SENSITIVITY.csv')
sigs={}
for r in bs:
    key=f"{r['trait']} {r['model']} {r['threshold']}"
    sigs.setdefault(key,[])
    if r['bh_q'] and float(r['bh_q'])<=.05:sigs[key].append(f"{r['cluster']} (Z={float(r['z_score']):.3f}, p={float(r['p_emp']):.5g}, q={float(r['bh_q']):.5g})")
by['CLM-05']['claim_statement']='CTS and DPN cell-type specificity enrichment depends on threshold and physical-block calibration; perineurial and damageSC enrichment is not robust to all block models'
by['CLM-05']['evidence_summary']='B=10000; '+'; '.join(k+': '+(', '.join(v) or 'none at BH q<=0.05') for k,v in sigs.items())
by['CLM-05']['source_csv_or_script']=root+'/results/phase2_pillar2/Pillar2_24cluster_GWAS_enrichment_LENGTH_CORRECTED.csv; '+root+'/results/phase2_pillar2/Pillar2_24cluster_GWAS_enrichment_LD_BLOCK_SENSITIVITY.csv; '+root+'/scripts/08b_pillar2_length_corrected_24cluster.py'
by['CLM-05']['evidence_strength']='Sensitivity-dependent; physical blocks are not reference-panel LD'
by['CLM-05']['key_limitation']='Fixed 1-Mb windows can leave cross-boundary LD; strict DPN GWS has one non-MHC physical locus. No consistent perineurial or damageSC FDR enrichment across block models.'
by['CLM-05']['allowed_wording']='Candidate cell-type enrichment with explicitly reported model dependence'
ct=read('results/phase2_pillar2/Pillar2_CTS_x_DPN_locus_coloc.csv')
by['CLM-06']['claim_statement']='Full-region CTS x DPN colocalization is weak; tibial-nerve eGene prioritization remains unverified pending complete nominal data'
by['CLM-06']['evidence_summary']='; '.join(f"{r['locus']}: n_snps={r['n_snps']}, PP.H4={float(r['PP_H4']):.6g}, conservative PP.H4={float(r['PP_H4_p12_5e6']):.6g}" for r in ct)+'; legacy eGene PP.H4 values are withheld from primary evidence; no surviving full-region eGene set can yet be established. Xenium exact panel overlap is unmeasured (download blocked); original paper reports custom 99-gene panel.'
by['CLM-06']['evidence_strength']='Direct GWAS coloc verified; eGene and Xenium coverage BLOCKED'
by['CLM-06']['key_limitation']='Complete nominal GTEx downloads and authoritative Xenium panel unavailable under current network restrictions; absence of verification is not evidence of absent colocalization or zero panel coverage.'
by['CLM-06']['allowed_wording']='No confirmed full-region colocalized eGene claim until all SNP-density and mirror gates pass'
by['CLM-06']['source_csv_or_script']+='; '+root+'/data/processed/GTEx_v8/nominal_cache/download_status.csv; '+root+'/results/phase2_upgrade95/GSE285984_Xenium_panel_coverage_audit.csv'
lr=read('results/phase2_strengthening/Argon_Check2_LR_Correlations_Summary.csv')
pa=read('results/phase2_strengthening/Schwann_4state_paired_stats.csv')
by['CLM-04']['evidence_summary']+='; '+ '; '.join(f"{r['subset']}: n={r['n']}, rho={float(r['rho']):.6g}, p={float(r['p_value']):.6g}" for r in lr)+'; '+ '; '.join(f"{r['test']}: paired n={r['n']}, p={float(r['p_value']):.6g}" for r in pa)
by['CLM-04']['source_csv_or_script']+='; '+root+'/results/phase2_strengthening/Argon_Check2_LR_Correlations_Summary.csv; '+root+'/results/phase2_strengthening/Schwann_4state_paired_stats.csv'
# Recomputed Hallmark values supersede earlier narrative estimates.
hall=read('results/phase2_pillar1/Hallmark_GSEA_concordance.csv')
emt=next(r for r in hall if r['pathway']=='HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION')
by['CLM-04']['evidence_summary']='Hallmark EMT: '+', '.join(f"{k}={float(v):.6g}" for k,v in emt.items() if k!='pathway')+'; '+'; '.join(f"{r['subset']}: n={r['n']}, rho={float(r['rho']):.6g}, p={float(r['p_value']):.6g}" for r in lr)+'; '+'; '.join(f"{r['test']}: paired n={r['n']}, p={float(r['p_value']):.6g}" for r in pa)
by['CLM-04']['key_limitation']+='; complete three-state PNP intersection is 21, not the plan assumption 22 (S07 lacks QC-passed mySC). LOO eGene extension is blocked by nominal data; core-program analysis alone is available.'
with (P/'records/claim-evidence-ledger.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=header,quoting=csv.QUOTE_ALL);w.writeheader();w.writerows(rows)
assert len(rows)==7

# Final local nominal/panel evidence supersedes historical blocked status.
if (P/"results/phase2_upgrade95/Mirror_nominal_coverage.csv").exists():
    import runpy
    runpy.run_path(str(P/"scripts/argon_finalize_local_evidence.py"),run_name="__main__")
