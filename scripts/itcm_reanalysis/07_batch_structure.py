"""
批次結構診斷：對照組、重複、組間差異與正對照（2026-11-25）

背景
  06_same_compound_check.py 發現：同批次兩個不同藥物的 v4 moderated t 相關中位數 0.43，
  跨批次只有 0.01；同一化合物在兩個批次的結果沒有重現。
  這支程式用原始表現矩陣找原因。

在專案根目錄執行：
  python scripts/07_batch_structure.py
（需要 data/、results/v4_limma_loess/ITCM_log2FC_v4_limma_loess.txt；
 Python 套件：numpy、pandas、matplotlib、scikit-learn；約 1 分鐘）

輸出（results/qc/）
  batch_structure_v4.txt     每批一行：對照組是否離群、重複編號效應、組間/組內變異比
  er_positive_control_v4.txt 每個藥物的雌激素標靶分數（正對照）
  batch_pca.png              每批 PCA（PC1 vs PC2），紅色為 DMSO 對照組

檢查項目
  1. 對照組是否離群：每組 3 重複的平均（log2(TPM+1)）當作組中心，
     計算各組中心到「全批組中心的中位數」的距離，看對照組排第幾。
  2. 重複編號效應：扣掉組平均後的殘差，比較「不同組、同編號（_1 vs _1）」與
     「不同組、不同編號」的相關。若前者明顯較高，表示同編號的樣本是一起處理的。
  3. 組間 / 組內變異比：每個基因，組平均之間的穩健變異（MAD²，不受少數強效藥物影響）
     除以「只有重複雜訊時，組平均應有的變異」（組內變異 / 3）。
     如果大部分藥物都沒效果、重複彼此獨立，這個比值應接近 1。
  4. 雌激素正對照：MCF7 是 ER 陽性細胞，植物雌激素應讓 GREB1、PGR、TFF1 等基因上升。
     用 v4 log2FC 計算 ER 標靶平均，扣掉同批其他藥物的中位數後轉成穩健 z 分數。
  5. 批次內分群：每批在 PC1–PC2 上做 k-means（k=2），列出少數群的組別。
     k-means 一定會分出兩群，所以要看分群是否明顯（PCA 圖）以及是否和編號連續有關，
     不能單看有沒有分群。輸出 batch_subclusters_v4.txt。

前處理
  與 02_limma.R 相同：每個樣本縮放成總和 1e6（FPKM 轉 TPM）、log2(TPM + 1)、
  每批只用至少一組平均 TPM >= 1 的基因。這裡不做 cyclic loess，因為要看的是組層級的差異，
  loess 只校正樣本層級的整體偏差。
"""
import argparse
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans

MIN_TPM = 1.0
ER_GENES = ['GREB1', 'PGR', 'TFF1', 'PDZK1', 'MYB', 'EGR3', 'AREG', 'CXCL12']
# 已知或可能具雌激素活性的化合物（依 metadata 名稱）
PHYTOESTROGENS = ['S7S22', 'S16S11', 'S3S1', 'S3S5', 'S19', 'S4S16', 'S4S3', 'S2S17',
                  'S3S19', 'S3S20', 'S10S16', 'S4S12', 'S14S13', 'S3S3', 'S8S25', 'S11S18']


def read_meta(path):
    md = pd.read_csv(path, sep='\t', encoding='utf-8')
    treat = md.iloc[:, 5].astype(str).str.strip()
    ctrl = md.iloc[:, 6].astype(str).str.strip()
    return (pd.Series(ctrl.values, index=treat.values),
            pd.Series(md['Name(ENG)'].values, index=treat.values))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--expr', default='data/expression matrix.txt')
    ap.add_argument('--meta', default='data/metadata.txt')
    ap.add_argument('--fc', default='results/v4_limma_loess/ITCM_log2FC_v4_limma_loess.txt')
    ap.add_argument('--outdir', default='results/qc')
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    expr = pd.read_csv(args.expr, sep='\t', index_col=0)
    batch, name = read_meta(args.meta)
    tpm = expr / expr.sum() * 1e6
    lg = np.log2(tpm + 1)
    grp = pd.Series([c.rsplit('_', 1)[0] for c in expr.columns], index=expr.columns)
    rep = pd.Series([c.rsplit('_', 1)[1] for c in expr.columns], index=expr.columns)

    controls = list(dict.fromkeys(batch.values))
    rows, cluster_rows = [], []
    fig, axes = plt.subplots(4, 5, figsize=(20, 16))
    for k, c in enumerate(controls):
        groups = [c] + batch.index[batch == c].tolist()
        S = grp.index[grp.isin(groups)]
        g = grp[S]
        gm_tpm = pd.DataFrame({x: tpm[g.index[g == x]].mean(axis=1) for x in groups})
        keep = (gm_tpm >= MIN_TPM).any(axis=1)
        X = lg.loc[keep, S]
        means = pd.DataFrame({x: X[g.index[g == x]].mean(axis=1) for x in groups})

        # 1. 對照組是否離群
        center = means.median(axis=1)
        dist = np.sqrt((means.sub(center, axis=0) ** 2).sum())
        rank = int((dist > dist[c]).sum()) + 1

        # 2. 重複編號效應
        resid = X.copy()
        for x in groups:
            cols = g.index[g == x]
            resid[cols] = X[cols].sub(means[x], axis=0)
        C = np.corrcoef(resid.T.values)
        gi, ri = g.values, rep[S].values
        iu = np.triu_indices(len(S), 1)
        diff_g = gi[iu[0]] != gi[iu[1]]
        same_r = ri[iu[0]] == ri[iu[1]]

        # 3. 組間 / 組內變異比
        within = pd.DataFrame({x: X[g.index[g == x]].var(axis=1, ddof=1) for x in groups}).mean(axis=1)
        mad = means.sub(means.median(axis=1), axis=0).abs().median(axis=1) * 1.4826
        ratio = mad ** 2 / (within / 3)

        rows.append({
            'control': c, 'n_groups': len(groups), 'n_genes': int(keep.sum()),
            'control_dist': round(float(dist[c]), 1),
            'treat_dist_median': round(float(dist.drop(c).median()), 1),
            'control_rank': f'{rank}/{len(groups)}',
            'resid_r_same_rep': round(float(np.median(C[iu][diff_g & same_r])), 3),
            'resid_r_diff_rep': round(float(np.median(C[iu][diff_g & ~same_r])), 3),
            'between_within_ratio_median': round(float(ratio.median()), 2),
            'frac_genes_ratio_gt2': round(float((ratio > 2).mean()), 2),
        })

        # PCA（樣本層級，基因中心化）
        Z = X.sub(X.mean(axis=1), axis=0).values
        U, s, Vt = np.linalg.svd(Z, full_matrices=False)
        pcs = Vt[:2].T * s[:2]
        ve = s ** 2 / (s ** 2).sum()

        # 5. 批次內分群：PC1–PC2 上做 k-means（k=2），看是否和藥物編號連續有關
        lab = KMeans(2, n_init=10, random_state=0).fit_predict(pcs)
        frac = pd.Series(lab, index=g.values).groupby(level=0).mean()
        minority = 1 if (frac >= 0.5).sum() <= (frac < 0.5).sum() else 0
        for x in groups:
            f = frac[x] if minority == 1 else 1 - frac[x]
            cluster_rows.append({'control': c, 'group': x, 'name_ENG': name.get(x, 'DMSO control'),
                                 'frac_reps_in_minority_cluster': round(float(f), 2),
                                 'minority_cluster': f >= 0.5})
        rows[-1]['n_groups_minority_cluster'] = int(sum(
            1 for x in groups if (frac[x] if minority == 1 else 1 - frac[x]) >= 0.5))
        rows[-1]['control_in_minority_cluster'] = bool(
            (frac[c] if minority == 1 else 1 - frac[c]) >= 0.5)
        ax = axes.flat[k]
        isc = (g == c).values
        ax.scatter(pcs[~isc, 0], pcs[~isc, 1], s=10, c='0.6')
        ax.scatter(pcs[isc, 0], pcs[isc, 1], s=40, c='red', label='DMSO control')
        ax.set_title(f'{c} (n={len(groups)} groups)  ctrl rank {rank}/{len(groups)}', fontsize=10)
        ax.set_xlabel(f'PC1 {ve[0]:.0%}'); ax.set_ylabel(f'PC2 {ve[1]:.0%}')
    for ax in axes.flat[len(controls):]:
        ax.axis('off')
    axes.flat[0].legend(loc='best', fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(args.outdir, 'batch_pca.png'), dpi=110)

    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(args.outdir, 'batch_structure_v4.txt'), sep='\t', index=False,
               encoding='utf-8-sig')
    pd.DataFrame(cluster_rows).to_csv(os.path.join(args.outdir, 'batch_subclusters_v4.txt'),
                                      sep='\t', index=False, encoding='utf-8-sig')
    with pd.option_context('display.width', 250, 'display.max_columns', 20):
        print(res.to_string(index=False))
    print(f'\n組間/組內變異比：各批中位數的中位數 {res.between_within_ratio_median.median():.2f}'
          f'（範圍 {res.between_within_ratio_median.min():.2f}–{res.between_within_ratio_median.max():.2f}）')

    # 4. 雌激素正對照
    fc = pd.read_csv(args.fc, sep='\t', index_col=0)
    genes = [x for x in ER_GENES if x in fc.index]
    score = fc.loc[genes].mean()
    b = batch.reindex(score.index)
    cen = score - score.groupby(b).transform('median')
    z = (cen - cen.median()) / (1.4826 * (cen - cen.median()).abs().median())
    er = pd.DataFrame({'treat': score.index, 'name_ENG': name.reindex(score.index).values,
                       'control': b.values, 'ER_log2FC_mean': score.round(3).values,
                       'ER_batch_centered_z': z.round(2).values,
                       'ER_pct_rank': (z.rank(pct=True) * 100).round(1).values,
                       'phytoestrogen': score.index.isin(PHYTOESTROGENS)})
    er.sort_values('ER_batch_centered_z', ascending=False).to_csv(
        os.path.join(args.outdir, 'er_positive_control_v4.txt'), sep='\t', index=False,
        encoding='utf-8-sig')
    pe = er[er.phytoestrogen]
    print(f'\nER 標靶基因：{genes}')
    print(f'植物雌激素 {len(pe)} 個：百分位排名平均 {pe.ER_pct_rank.mean():.1f}'
          f'（隨機期望 50），中位數 {pe.ER_pct_rank.median():.1f}')
    print(pe.sort_values('ER_pct_rank', ascending=False)[
        ['treat', 'name_ENG', 'control', 'ER_log2FC_mean', 'ER_batch_centered_z', 'ER_pct_rank']].to_string(index=False))
    top = er.sort_values('ER_batch_centered_z', ascending=False).head(15)
    print('\nER 分數最高的 15 個藥物（批次分佈：', top.control.value_counts().to_dict(), '）')
    print(top[['treat', 'name_ENG', 'control', 'ER_batch_centered_z', 'phytoestrogen']].to_string(index=False))


if __name__ == '__main__':
    main()
