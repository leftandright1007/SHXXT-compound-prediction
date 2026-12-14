"""
比較 v4（limma vs DMSO）與 v5 / v5b（以同批其他藥物為參考的穩健 z）（2026-11-25）

在專案根目錄執行：
  python scripts/09_compare_versions.py
（需先跑完 02_limma.R loess、08_v5_robust_z.R batch；若有 v5b 也會一起比較）

輸出：results/qc/compare_versions.txt（摘要）、results/qc/compare_versions_detail.txt（每個檢驗的細項）

檢驗項目（每一項都說明「好的方法應該怎樣」）
  A. 顯著基因數：每個藥物 FDR < 0.05 的基因數分佈。
  B. 校準：所有藥物 × 基因的 |統計量| 中位數。若大多數藥物對大多數基因無效，
     標準常態的 |z| 中位數應約 0.67；明顯偏大代表雜訊被低估。
  C. 批次結構：同批次 vs 跨批次藥物配對的 Spearman 相關中位數。
     好的方法：同批次相關應接近 0（不被共用參考或批次訊號主導）。
  D. 同化合物跨批次重現：同化合物配對的相關，在「同樣兩批其他藥物配對」中的百分位。
     好的方法：百分位高（> 90）。
  E. 雌激素正對照：ER 標靶基因（GREB1、PGR、TFF1、PDZK1、MYB、EGR3、AREG、CXCL12）
     統計量平均的排名。好的方法：植物雌激素排名高、前段不被單一批次佔據。
  F. 細胞毒性正對照：補充資料 Table S1 中因 10 μM 存活率 < 40% 而降低濃度的 6 個成分
     （S17S1、S17S2、S17S4–S17S7）。好的方法：它們的顯著基因數應在前段。
     注意：這 6 個都在 S17 批，而且彼此相鄰，v5 若同批多數藥物都很強，會互相抵銷。

統計量：v4 用 moderated t；v5、v5b 用 robust z。都只用每個版本有檢定的基因。
"""
import os

import numpy as np
import pandas as pd

VERSIONS = {
    'v4':  ('results/v4_limma_loess', 'v4_limma_loess', 'modT'),
    'v5':  ('results/v5_robust_z', 'v5_robust_z', 'z'),
    'v5b': ('results/v5b_robust_z_sub', 'v5b_robust_z_sub', 'z'),
}
META = 'data/metadata.txt'
OUT = 'results/qc/compare_versions.txt'
OUT_DETAIL = 'results/qc/compare_versions_detail.txt'

PAIRS = [('S7S2', 'S16S19', 'Liensinine / 高氯酸鹽'),
         ('S16S22', 'S17S12', 'Hyoscyamine / 硫酸鹽'),
         ('S8S4', 'S17S25', 'Germacrone / cis,trans-'),
         ('S5S12', 'S14S6', 'endo-Borneol / (-)-Borneol（待確認）')]
ER_GENES = ['GREB1', 'PGR', 'TFF1', 'PDZK1', 'MYB', 'EGR3', 'AREG', 'CXCL12']
PHYTOESTROGENS = ['S7S22', 'S16S11', 'S3S1', 'S3S5', 'S19', 'S4S16', 'S4S3', 'S2S17',
                  'S3S19', 'S3S20', 'S10S16', 'S4S12', 'S14S13', 'S3S3', 'S8S25', 'S11S18']
CYTOTOXIC = ['S17S1', 'S17S2', 'S17S4', 'S17S5', 'S17S6', 'S17S7']


def spearman_matrix(df):
    r = df.rank(axis=0).to_numpy()
    r = (r - r.mean(0)) / r.std(0)
    return pd.DataFrame(r.T @ r / r.shape[0], index=df.columns, columns=df.columns)


def main():
    md = pd.read_csv(META, sep='\t', encoding='utf-8')
    treat = md.iloc[:, 5].astype(str).str.strip()
    batch = pd.Series(md.iloc[:, 6].astype(str).str.strip().values, index=treat.values)
    name = pd.Series(md['Name(ENG)'].values, index=treat.values)

    summary, detail = [], []
    for v, (d, tag, stat) in VERSIONS.items():
        if not os.path.exists(f'{d}/ITCM_FDR_{tag}.txt'):
            print(f'略過 {v}：找不到結果'); continue
        q = pd.read_csv(f'{d}/ITCM_FDR_{tag}.txt', sep='\t', index_col=0)
        t = pd.read_csv(f'{d}/ITCM_{stat}_{tag}.txt', sep='\t', index_col=0)
        cols = list(t.columns)
        row = {'version': v, 'statistic': stat}

        # A. 顯著基因數
        nsig = (q < 0.05).sum()
        row.update({'nFDR05_median': float(nsig.median()), 'nFDR05_mean': round(float(nsig.mean()), 1),
                    'n_drugs_zero_sig': int((nsig == 0).sum()),
                    'nFDR05_p90': float(nsig.quantile(.9))})

        # B. 校準
        row['median_abs_stat'] = round(float(np.nanmedian(np.abs(t.values))), 3)

        # C. 批次結構
        common = t.dropna(axis=0, how='any')
        cor = spearman_matrix(common)
        b = batch.reindex(cols).to_numpy()
        iu = np.triu_indices(len(cols), 1)
        same = b[iu[0]] == b[iu[1]]
        vals = cor.to_numpy()[iu]
        row['r_within_batch'] = round(float(np.median(vals[same])), 3)
        row['r_cross_batch'] = round(float(np.median(vals[~same])), 3)

        # D. 同化合物
        pct = []
        for a, bb, desc in PAIRS:
            gx = [c for c in cols if batch[c] == batch[a] and c not in (a, bb)]
            gy = [c for c in cols if batch[c] == batch[bb] and c not in (a, bb)]
            null = cor.loc[gx, gy].to_numpy().ravel()
            r = float(cor.loc[a, bb]); p = float((null < r).mean() * 100)
            pct.append(p)
            detail.append({'version': v, 'test': 'same_compound', 'item': f'{a}/{bb} {desc}',
                           'value': round(r, 3), 'percentile': round(p, 1)})
        row['same_compound_pct_mean'] = round(float(np.mean(pct)), 1)
        row['same_compound_n_gt90'] = int(sum(p > 90 for p in pct))

        # E. 雌激素正對照
        genes = [g for g in ER_GENES if g in t.index]
        er = t.loc[genes].mean()
        erp = er.rank(pct=True) * 100
        top15 = er.sort_values(ascending=False).head(15).index
        row['ER_phyto_pct_mean'] = round(float(erp[PHYTOESTROGENS].mean()), 1)
        row['ER_phyto_in_top15'] = int(sum(x in PHYTOESTROGENS for x in top15))
        row['ER_top15_max_from_one_batch'] = int(batch[top15].value_counts().max())
        for x in top15:
            detail.append({'version': v, 'test': 'ER_top15', 'item': f'{x} {name[x]} ({batch[x]})',
                           'value': round(float(er[x]), 3), 'percentile': round(float(erp[x]), 1)})

        # F. 細胞毒性正對照
        nsp = nsig.rank(pct=True) * 100
        absmean = t.abs().mean().rank(pct=True) * 100
        row['cytotox_nsig_pct_mean'] = round(float(nsp[CYTOTOXIC].mean()), 1)
        row['cytotox_absstat_pct_mean'] = round(float(absmean[CYTOTOXIC].mean()), 1)
        for x in CYTOTOXIC:
            detail.append({'version': v, 'test': 'cytotoxic', 'item': f'{x} {name[x]}',
                           'value': int(nsig[x]), 'percentile': round(float(absmean[x]), 1)})
        summary.append(row)

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    s = pd.DataFrame(summary).set_index('version').T
    s.to_csv(OUT, sep='\t', encoding='utf-8-sig')
    pd.DataFrame(detail).to_csv(OUT_DETAIL, sep='\t', index=False, encoding='utf-8-sig')
    with pd.option_context('display.width', 200):
        print(s.to_string())
        dd = pd.DataFrame(detail)
        for test in ['same_compound', 'cytotoxic']:
            print(f'\n--- {test} ---')
            print(dd[dd.test == test].pivot(index='item', columns='version',
                                            values=['value', 'percentile']).to_string())
    print(f'\n寫出 {OUT}、{OUT_DETAIL}')


if __name__ == '__main__':
    main()
