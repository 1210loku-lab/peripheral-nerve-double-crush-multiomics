import csv
from pathlib import Path
P=Path(__file__).resolve().parents[1]; root=str(P)
def read(p):
 with open(P/p) as f:return list(csv.DictReader(f))
rows=read('records/claim-evidence-ledger.csv');by={x['claim_id']:x for x in rows}
z=read('results/phase2_pillar2/Pillar2_GTEx_TibialNerve_coloc.csv');surv=[r for r in z if float(r['PP_H4'])>=.7]
m=read('results/phase2_upgrade95/Mirror_nominal_coverage.csv');kd=read('results/phase2_strengthening/Argon_Check1_VirtualKD_CLR_and_WithinCase.csv')
b=by['CLM-06'];b['claim_statement']='Full-region tibial-nerve colocalization supports 10 CTS eGenes and one DPN eGene; TGFB2 does not colocalize with either trait'
b['evidence_summary']='; '.join(f"{r['trait']} {r['gene']}: n={r['n_snps']}, H4={float(r['PP_H4']):.8g}, H4_p12_5e6={float(r['PP_H4_p12_5e6']):.8g}" for r in surv)+ '; TGFB2: '+ '; '.join(f"{r['trait']} H4={float(r['PP_H4']):.8g}" for r in z if r['gene']=='TGFB2')+'; mirror nominal coverage: '+ '; '.join(f"{r['gene']} {r['trait']} {float(r['nominal_coverage_pct']):.5f}%" for r in m)+'; authoritative Xenium panel n=99: Core45 0/45; TGFB2/TGFBR2 0/2; surviving eGenes 0/11.'
b['evidence_strength']='Full-region coloc verified at default prior; mirror gate partially failed'
b['key_limitation']='Single causal variant assumption; correlated neighboring eGenes are not independent loci. UBP1/RNF123/UBA7/RBM5 fall below H4=0.70 at conservative prior. Only CLOCK and AKR1C2 mirrors reach 80% of full regional FinnGen variants; PLOD1 74.8471%, with absent eQTL measurements retained as NA. Target genes absent from 99-gene Xenium panel; spatial localization cannot be tested for these targets.'
b['allowed_wording']='Candidate colocalized eGenes at stated priors; no TGFB2 genetic colocalization or target-specific Xenium validation'
b['source_csv_or_script']='; '.join(root+'/'+p for p in ['results/phase2_pillar2/Pillar2_GTEx_TibialNerve_coloc.csv','results/phase2_pillar2/Pillar2_CTS_x_DPN_locus_coloc.csv','results/phase2_upgrade95/Mirror_nominal_coverage.csv','results/phase2_upgrade95/GSE285984_Xenium_panel_coverage_audit.csv','scripts/08c_pillar2_gtex_tibial_coloc.R','scripts/argon_xenium_audit.R'])
b=by['CLM-04'];b['key_limitation']=b['key_limitation'].split(' LOO eGene extension')[0]+' LOO slopes describe association, not intervention; Within-PNP and all37 CLR-adjusted models differ.'
b['evidence_summary']=b['evidence_summary'].split('; non-MHC eGene LOO')[0]
b['evidence_summary']+='; non-MHC eGene LOO (Within-PNP n=33; BH across all tested candidates): '+'; '.join(f"{r['gene']} delta={float(r['delta_within_PNP']):.8g}, p={float(r['p_within_PNP']):.8g}, q={float(r['q_within']):.8g}; all37 CLR q={float(r['q_adj']):.8g}" for r in kd if r['role']=='GTEx_Coloc_eGene')
b['source_csv_or_script']=b['source_csv_or_script'].split('; '+root+'/results/phase2_strengthening/Argon_Check1')[0]
b['source_csv_or_script']+='; '+root+'/results/phase2_strengthening/Argon_Check1_VirtualKD_CLR_and_WithinCase.csv; '+root+'/scripts/11_argon_micro_verifications.R'
b['figure_path']=b['figure_path'].split(';')[0]
b['figure_path']+='; '+root+'/results/figures/Fig6_Schwann_Trajectory_LR_and_VirtualKD.pdf'
with open(P/'records/claim-evidence-ledger.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),quoting=csv.QUOTE_ALL);w.writeheader();w.writerows(rows)
