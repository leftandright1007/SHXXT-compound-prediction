"""
ITCM 每個藥物的品質指標（QC）表（2026-11-24）

在專案根目錄執行：python scripts/03_qc_report.py
（需先跑完 02_limma.R 的 sum、mor、loess 三種版本）
（選用，有就加欄位：06、07、08 的輸出，以及 data/ITCM_Supplementary_Table.xlsx）

2026-11-25 更新：原始資料為 FPKM，欄名 raw_TPM_sum / TPM_sum_ratio 改為 raw_FPKM_sum / FPKM_sum_ratio；
新增 concentration、in_minority_subcluster、control_in_minority_subcluster、batch_shared_R2、n_FDR05_v5。

輸出：results/qc/ITCM_QC_per_drug.txt（496 行，每行一個藥物；UTF-8 with BOM，Excel 可直接開）
欄位與標記規則的說明見 the README of this repository。
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

EXPR_FILE = 'data/expression matrix.txt'
META_FILE = 'data/metadata.txt'
VERSIONS = ['v2_limma_sum', 'v3_limma_mor', 'v4_limma_loess']
SHORT = {'v2_limma_sum': 'v2', 'v3_limma_mor': 'v3', 'v4_limma_loess': 'v4'}
OUT = 'results/qc/ITCM_QC_per_drug.txt'

# 標記門檻
SUM_RATIO_LIMIT = 1.3   # 處理組/對照組 原始 FPKM 總和比例超出 [1/1.3, 1.3]
MOR_RATIO_LIMIT = 1.15  # median-of-ratios 額外校正量超出 [1/1.15, 1.15]
TREND_LIMIT = 0.5       # 表現量趨勢（總和標準化下）絕對值 > 0.5
REP_R_LIMIT = 0.95      # 組內重複最低相關係數 < 0.95
# 表現量分層（用兩組平均 TPM）
LOW = (1, 20)           # 低表現基因
HIGH = (100, np.inf)    # 高表現基因


SUPP_TABLE = 'data/ITCM_Supplementary_Table.xlsx'          # 論文補充資料 Table S1（濃度）
SUBCLUSTER = 'results/qc/batch_subclusters_v4.txt'          # 07_batch_structure.py
BATCH_R2 = 'results/qc/batch_shared_signal_v4.txt'          # 06_same_compound_check.py
V5_FDR = 'results/v5_robust_z/ITCM_FDR_v5_robust_z.txt'     # 08_v5_robust_z.R batch


def add_structure_columns(qc):
    """加入批次結構相關欄位（2026-11-25）。檔案不存在時該欄位留空，不影響其他欄位。
    這些欄位不併入 flags／n_flags，以免改變原本 98 個標記藥物的定義。"""
    if os.path.exists(SUPP_TABLE):
        s1 = pd.read_excel(SUPP_TABLE, sheet_name='Table S1', header=1)
        qc['concentration'] = qc['NO'].map(s1.set_index('NO')['Concentration'])
    if os.path.exists(SUBCLUSTER):
        sub = pd.read_csv(SUBCLUSTER, sep='\t', encoding='utf-8-sig').set_index('group')
        qc['in_minority_subcluster'] = qc['treat'].map(sub['minority_cluster'])
        ctrl_min = sub.loc[sub.index.isin(qc['control']), 'minority_cluster']
        qc['control_in_minority_subcluster'] = qc['control'].map(ctrl_min)
    if os.path.exists(BATCH_R2):
        r2 = pd.read_csv(BATCH_R2, sep='\t', encoding='utf-8-sig').set_index('treat')['batch_R2']
        qc['batch_shared_R2'] = qc['treat'].map(r2)
    if os.path.exists(V5_FDR):
        q5 = pd.read_csv(V5_FDR, sep='\t', index_col=0)
        qc['n_FDR05_v5'] = qc['treat'].map((q5 < 0.05).sum())
    return qc


def read(version, name):
    return pd.read_csv(f'results/{version}/ITCM_{name}_{version}.txt', sep='\t', index_col=0)


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    expr = pd.read_csv(EXPR_FILE, sep='\t', index_col=0)
    md = pd.read_csv(META_FILE, sep='\t', encoding='utf-8')
    md['treat'] = md.iloc[:, 5].astype(str).str.strip()
    md['ctrl'] = md.iloc[:, 6].astype(str).str.strip()

    cols = lambda g: [f'{g}_{i}' for i in (1, 2, 3)]
    raw_sum = expr.sum()
    tpm = expr / raw_sum * 1e6          # 原始資料為 FPKM；縮放成總和 1e6 即 FPKM 轉 TPM
    log_sum = np.log2(tpm + 1)
    expressed_any = expr.max(1) >= 1
    sf = pd.read_csv('results/v3_limma_mor/size_factors_v3_limma_mor.txt', sep='\t', index_col=0)['size_factor']

    fc = {v: read(v, 'log2FC') for v in VERSIONS}
    q = {v: read(v, 'FDR') for v in VERSIONS}
    deg = {v: ((q[v] < 0.05) & (fc[v].abs() > 1)).sum() for v in VERSIONS}
    sig = {v: (q[v] < 0.05).sum() for v in VERSIONS}

    def rep_min_r(g):
        r = log_sum.loc[expressed_any, cols(g)].corr().values
        return float(r[np.triu_indices(3, 1)].min())

    rows = []
    for _, m in md.iterrows():
        t, c = m['treat'], m['ctrl']
        avg = (tpm[cols(t)].mean(1) + tpm[cols(c)].mean(1)) / 2
        low = (avg >= LOW[0]) & (avg < LOW[1])
        high = avg >= HIGH[0]
        sum_ratio = raw_sum[cols(t)].mean() / raw_sum[cols(c)].mean()
        mor_ratio = float(np.exp(np.log(sf[cols(t)]).mean() - np.log(sf[cols(c)]).mean()))
        r_t, r_c = rep_min_r(t), rep_min_r(c)

        row = {'NO': m['NO'], 'Name_ENG': m['Name(ENG)'], 'Name_CHN': m['Name(CHN)'],
               'treat': t, 'control': c,
               'raw_FPKM_sum_treat': round(raw_sum[cols(t)].mean()),
               'raw_FPKM_sum_control': round(raw_sum[cols(c)].mean()),
               'FPKM_sum_ratio': round(sum_ratio, 3),
               'MoR_extra_ratio': round(mor_ratio, 3)}
        for v in VERSIONS:
            f = fc[v][t]
            row[f'trend_{SHORT[v]}'] = round(float(f[high].median() - f[low].median()), 3)
        row['rep_min_r_treat'] = round(r_t, 3)
        row['rep_min_r_control'] = round(r_c, 3)
        for v in VERSIONS:
            row[f'n_FDR05_{SHORT[v]}'] = int(sig[v][t])
        for v in VERSIONS:
            row[f'n_DEG_{SHORT[v]}'] = int(deg[v][t])

        flags = []
        if not (1 / SUM_RATIO_LIMIT <= sum_ratio <= SUM_RATIO_LIMIT):
            flags.append('FPKM總和差異大')
        if not (1 / MOR_RATIO_LIMIT <= mor_ratio <= MOR_RATIO_LIMIT):
            flags.append('標準化校正量大')
        if abs(row['trend_v2']) > TREND_LIMIT:
            flags.append('表現量趨勢偏差')
        if min(r_t, r_c) < REP_R_LIMIT:
            flags.append('重複一致性低')
        row['n_flags'] = len(flags)
        row['flags'] = ';'.join(flags)
        rows.append(row)

    qc = pd.DataFrame(rows)
    qc = add_structure_columns(qc)
    qc.to_csv(OUT, sep='\t', index=False, encoding='utf-8-sig')
    print(f'寫出 {OUT}：{len(qc)} 個藥物\n')

    # ---- 摘要 ----
    a_sum = np.log2(qc['FPKM_sum_ratio']).abs()
    a_mor = np.log2(qc['MoR_extra_ratio']).abs()
    a_tr = qc['trend_v2'].abs()
    print('版本  DEG-|總和比例|  DEG-|MoR校正|  DEG-|趨勢v2|  |趨勢|中位數  |趨勢|>0.5  DEG中位數  DEG平均  DEG=0  DEG>=10  FDR05中位數')
    for v in VERSIONS:
        s = SHORT[v]; d = qc[f'n_DEG_{s}']; tr = qc[f'trend_{s}'].abs()
        print(f'{s:4s}  {spearmanr(d, a_sum)[0]:13.3f}  {spearmanr(d, a_mor)[0]:13.3f}  {spearmanr(d, a_tr)[0]:12.3f}  '
              f'{tr.median():12.3f}  {int((tr > .5).sum()):10d}  {d.median():9.1f}  {d.mean():7.1f}  {int((d == 0).sum()):5d}  '
              f'{int((d >= 10).sum()):7d}  {qc[f"n_FDR05_{s}"].median():10.1f}')
    for v in VERSIONS:
        d = qc[f'n_DEG_{SHORT[v]}']
        print(f'DEG {SHORT[v]} 分位數 10/25/50/75/90:', d.quantile([.1, .25, .5, .75, .9]).round(1).tolist())
    fl = qc['flags'].str.split(';').explode()
    print('\n標記次數:', fl[fl != ''].value_counts().to_dict(), '| 至少一個標記:', int((qc.n_flags > 0).sum()))
    print('\n差異基因最多（v4）:')
    print(qc.sort_values('n_DEG_v4', ascending=False).head(12)[
        ['Name_ENG', 'treat', 'FPKM_sum_ratio', 'trend_v2', 'trend_v4', 'n_DEG_v2', 'n_DEG_v3', 'n_DEG_v4', 'flags']].to_string())
    print('\nv2→v4 差異基因減少最多:')
    print(qc.assign(chg=qc.n_DEG_v4 - qc.n_DEG_v2).sort_values('chg').head(10)[
        ['Name_ENG', 'treat', 'trend_v2', 'trend_v4', 'n_DEG_v2', 'n_DEG_v4', 'flags']].to_string())
    print('\n未標記藥物 DEG 中位數 v2/v4:', qc.loc[qc.n_flags == 0, 'n_DEG_v2'].median(), qc.loc[qc.n_flags == 0, 'n_DEG_v4'].median(),
          ' 標記藥物:', qc.loc[qc.n_flags > 0, 'n_DEG_v2'].median(), qc.loc[qc.n_flags > 0, 'n_DEG_v4'].median())
    for v in ('v3_limma_mor', 'v4_limma_loess'):
        r = [fc['v2_limma_sum'][t].corr(fc[v][t], method='spearman') for t in fc[v].columns]
        print(f'log2FC Spearman v2 vs {SHORT[v]}: median {np.median(r):.3f}, min {np.min(r):.3f}')


if __name__ == '__main__':
    main()
