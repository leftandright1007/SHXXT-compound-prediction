"""
用 v4 的 moderated t 產生每個藥物的 GSEA Preranked 排序檔（.rnk）（2026-11-24）

在專案根目錄執行：
  python scripts/04_make_rnk.py                 v4（moderated t）-> results/v4_limma_loess/rnk/
  python scripts/04_make_rnk.py --version v5    v5（robust z）   -> results/v5_robust_z/rnk/
（需先跑完 02_limma.R loess［v5 另需 08_v5_robust_z.R batch］與 03_qc_report.py）
注意：基因名稱為舊版 HGNC 命名（MARCH、SEPT、HIST1H* 等），GSEAPreranked 建議選
Remap_Only 並搭配 MSigDB 的 Human_Gene_Symbol_with_Remapping chip 檔，否則部分基因對不到基因集。

輸出：
  results/v4_limma_loess/rnk/<NO>_<處理組>_<藥名>.rnk   496 個
      兩欄、無標題：gene_symbol<TAB>moderated t，由大到小排序；排除 nan（低表現、未檢定的基因）
  results/v4_limma_loess/rnk/rnk_index.txt
      每個 .rnk 對應的藥物、處理組、對照組、基因數與 QC 標記
"""
import os
import re
import numpy as np
import pandas as pd

import argparse

# 版本 -> (排序值檔案, 輸出資料夾)
SOURCES = {
    'v4': ('results/v4_limma_loess/ITCM_modT_v4_limma_loess.txt', 'results/v4_limma_loess/rnk'),
    'v5': ('results/v5_robust_z/ITCM_z_v5_robust_z.txt', 'results/v5_robust_z/rnk'),
}
QC = 'results/qc/ITCM_QC_per_drug.txt'


def safe_name(s, maxlen=60):
    """檔名只保留英數、底線、連字號；其餘字元換成底線。"""
    s = re.sub(r'[^A-Za-z0-9\-]+', '_', str(s)).strip('_')
    return s[:maxlen].rstrip('_') or 'drug'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--version', choices=list(SOURCES), default='v4',
                    help='v4：moderated t（vs DMSO）；v5：robust z（vs 同批其他藥物）')
    args = ap.parse_args()
    src, OUT_DIR = SOURCES[args.version]
    os.makedirs(OUT_DIR, exist_ok=True)
    modt = pd.read_csv(src, sep='\t', index_col=0)
    qc = pd.read_csv(QC, sep='\t', encoding='utf-8-sig')

    index_rows = []
    for _, r in qc.iterrows():
        t = r['treat']
        s = modt[t].dropna()
        s = s[np.isfinite(s)].sort_values(ascending=False, kind='mergesort')
        fname = f"{int(r['NO']):03d}_{t}_{safe_name(r['Name_ENG'])}.rnk"
        with open(os.path.join(OUT_DIR, fname), 'w', encoding='utf-8', newline='\n') as w:
            for gene, val in s.items():
                w.write(f'{gene}\t{val:.6g}\n')
        index_rows.append({
            'file': fname, 'NO': r['NO'], 'Name_ENG': r['Name_ENG'], 'Name_CHN': r['Name_CHN'],
            'treat': t, 'control': r['control'], 'n_genes': len(s),
            'n_pos': int((s > 0).sum()), 'n_neg': int((s < 0).sum()),
            'max_t': round(float(s.iloc[0]), 3), 'min_t': round(float(s.iloc[-1]), 3),
            'n_DEG_v4': r['n_DEG_v4'], 'n_FDR05_v5': r.get('n_FDR05_v5'),
            'flags': r['flags'] if isinstance(r['flags'], str) else '',
        })

    idx = pd.DataFrame(index_rows)
    idx.to_csv(os.path.join(OUT_DIR, 'rnk_index.txt'), sep='\t', index=False, encoding='utf-8-sig')
    print(f'寫出 {len(idx)} 個 .rnk 到 {OUT_DIR}')
    print(f"每檔基因數：最少 {idx.n_genes.min()}、中位數 {int(idx.n_genes.median())}、最多 {idx.n_genes.max()}")
    print('檔名重複：', idx.file.duplicated().sum())


if __name__ == '__main__':
    main()
