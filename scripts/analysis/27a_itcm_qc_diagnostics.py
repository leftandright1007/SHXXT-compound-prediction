#   用法（cwd = SHXXT_quant）：python 27a_itcm_qc_diagnostics.py
import sys, os
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8')
IT = r'data/ITCM_reanalysis/'
OLD = r'data/ITCM/'
OD = 'results/27_itcm_qc_sensitivity'; os.makedirs(OD, exist_ok=True)
qc = pd.read_csv(IT + 'results/qc/ITCM_QC_per_drug.txt', sep='\t')
qc['QC_flag'] = qc['flags'].notna() & (qc['flags'].astype(str).str.strip() != '')
qc['minority'] = qc['in_minority_subcluster'] == True
qc['excluded_E'] = qc['QC_flag'] | qc['minority']
z = pd.read_csv(IT + 'results/v5_robust_z/ITCM_z_v5_robust_z.txt', sep='\t', index_col=0)
qc['frac_absz_gt2'] = qc['treat'].map((z.abs() > 2).sum() / z.notna().sum())
fdr_old = pd.read_csv(OLD + 'ITCM_fdr.txt', sep='\t', index_col=0)
qc['n_FDR05_old'] = qc['treat'].map((fdr_old < 0.05).sum())
m = pd.read_csv('results/10_cctcm_coverage/三味藥成分_ccTCM對照ITCM.csv')
m = m[m.itcm_treat_col.notna()].drop_duplicates('itcm_treat_col')
role = {'berberine': '主要檢定：單一成分（黃連）', 'baicalin': '主要檢定：單一成分（黃芩）',
        'catechin': '主要檢定：單一成分（大黃，含量最高）', 'emodin': '主要檢定：單一成分（大黃，訊號最強）'}
HZ = {'Coptis': '黃連', 'skullcap': '黃芩', 'Rhubarb': '大黃'}
rows = []
for r in m.itertuples(index=False):
    q = qc.set_index('treat').loc[r.itcm_treat_col]
    rl = [f'主要檢定：{HZ[r.herb]}成分平均', '主要檢定：23 成分 → SHXXT']
    if r.compound in role: rl.insert(0, role[r.compound])
    rows.append(dict(herb=HZ[r.herb], compound=q['Name_ENG'], ITCM_id=r.itcm_treat_col, batch_DMSO=q['control'],
                     concentration=q['concentration'], QC_flag=q['flags'] if q['QC_flag'] else '', minority_subcluster=bool(q['minority']),
                     control_in_minority=bool(q['control_in_minority_subcluster']), excluded_in_S1=bool(q['excluded_E']),
                     frac_genes_absz_gt2=round(float(q['frac_absz_gt2']), 4), n_FDR05_v5=int(q['n_FDR05_v5']), n_FDR05_old_method=int(q['n_FDR05_old']),
                     batch_shared_R2=q['batch_shared_R2'], role='；'.join(rl)))
t2a = pd.DataFrame(rows).sort_values(['herb', 'compound'])
t2a.to_csv(f'{OD}/table2a_study_compounds.csv', index=False, encoding='utf-8-sig')
# 2b：各批次 E 比例；強度分布 池 vs 本研究成分
study = set(m.itcm_treat_col)
qc['group'] = np.where(qc['treat'].isin(study), '本研究 23 成分', '隨機基準池（其餘 473）')
b = qc.groupby('control').agg(n=('treat', 'size'), n_QC_flag=('QC_flag', 'sum'), n_minority=('minority', 'sum'), n_E=('excluded_E', 'sum'),
                             n_study=('treat', lambda s: s.isin(study).sum())).reset_index().rename(columns={'control': 'batch_DMSO'})
b['pct_E'] = (100 * b.n_E / b.n).round(1)
b.to_csv(f'{OD}/table2b_pool_by_batch.csv', index=False, encoding='utf-8-sig')
def dist(s): return pd.Series({'n': s.size, 'median': s.median(), 'Q1': s.quantile(.25), 'Q3': s.quantile(.75)})
d = pd.concat({'frac_absz_gt2': qc.groupby('group')['frac_absz_gt2'].apply(dist).unstack(),
               'n_FDR05_v5': qc.groupby('group')['n_FDR05_v5'].apply(dist).unstack()}, axis=0).round(4)
e = qc.groupby('group').agg(pct_QC_flag=('QC_flag', 'mean'), pct_minority=('minority', 'mean'), pct_E=('excluded_E', 'mean')).mul(100).round(1)
d.to_csv(f'{OD}/table2b_strength_pool_vs_study.csv', encoding='utf-8-sig'); e.to_csv(f'{OD}/table2b_flag_rate_pool_vs_study.csv', encoding='utf-8-sig')
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print(t2a.drop(columns=['role']).to_string(index=False)); print(); print(e); print(); print(d)
print('\n各批次（E 比例最高的 5 批）：'); print(b.sort_values('pct_E', ascending=False).head(5).to_string(index=False))
