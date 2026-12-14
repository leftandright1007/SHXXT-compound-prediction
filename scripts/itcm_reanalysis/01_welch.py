"""
ITCM MCF7 差異表現重算：Welch t-test 版本 v1（2026-11-24）

輸入：
  data/expression matrix.txt  基因 × 樣本 TPM（每組 3 重複，欄名 <組名>_1/_2/_3）
  data/test_control_id.txt    每行：處理組<TAB>對照組（496 個比較）

輸出（results/v1_welch_sum/；第一欄 gene_id，之後每欄一個處理組）：
  ITCM_log2FC_v1_welch_sum.txt
  ITCM_Pvalue_v1_welch_sum.txt
  ITCM_FDR_v1_welch_sum.txt

流程：
  1. 依欄名分組（去掉 _1/_2/_3），不依賴欄位順序
  2. 每個樣本重新縮放成總和 1e6（TPM 重新閉合）
  3. log2(TPM + 1)
  4. log2FC = mean(log2 處理組) - mean(log2 對照組)
  5. Welch t-test（雙尾、不假設等變異數）於 log2 值上
  6. FDR：每個比較分開做 Benjamini-Hochberg，
     只納入「處理組或對照組平均 TPM >= 1」且 p 值可計算的基因；其餘 FDR 為 NaN
"""
import numpy as np
import pandas as pd
from scipy.stats import t as t_dist
from statsmodels.stats.multitest import multipletests

import os
# 在專案根目錄執行：python scripts/01_welch.py
EXPR_FILE = 'data/expression matrix.txt'
PAIR_FILE = 'data/test_control_id.txt'
OUT_DIR = 'results/v1_welch_sum'
OUT_LOGFC = f'{OUT_DIR}/ITCM_log2FC_v1_welch_sum.txt'
OUT_P = f'{OUT_DIR}/ITCM_Pvalue_v1_welch_sum.txt'
OUT_FDR = f'{OUT_DIR}/ITCM_FDR_v1_welch_sum.txt'
MIN_TPM = 1.0      # 表現量過濾門檻（用於 FDR）
FLOAT_FMT = '%.6g'


def welch_ttest(a, b):
    """a, b: (genes, n) 陣列。回傳每個基因的 Welch t-test 雙尾 p 值。"""
    na, nb = a.shape[1], b.shape[1]
    ma, mb = a.mean(1), b.mean(1)
    va, vb = a.var(1, ddof=1), b.var(1, ddof=1)
    sa, sb = va / na, vb / nb
    se2 = sa + sb
    with np.errstate(divide='ignore', invalid='ignore'):
        t = (ma - mb) / np.sqrt(se2)
        df = se2 ** 2 / (sa ** 2 / (na - 1) + sb ** 2 / (nb - 1))
        p = 2 * t_dist.sf(np.abs(t), df)
    # 兩組變異數皆為 0：平均相同 -> NaN（無法檢定）；平均不同 -> p = 0（與 scipy 行為一致）
    zero = se2 == 0
    p[zero & (ma == mb)] = np.nan
    p[zero & (ma != mb)] = 0.0
    return p


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    expr =pd.read_csv(EXPR_FILE, sep='\t', index_col=0)
    print(f'讀入 {expr.shape[0]} 基因 × {expr.shape[1]} 樣本')

    # 2. 重新縮放成每個樣本總和 1e6
    tpm = expr / expr.sum(axis=0) * 1e6
    # 3. log2(TPM + 1)
    logm = np.log2(tpm + 1)

    # 1. 依欄名分組
    group_of = pd.Series([c.rsplit('_', 1)[0] for c in expr.columns], index=expr.columns)
    cols_of = {g: list(idx) for g, idx in group_of.groupby(group_of).groups.items()}

    pairs = [line.rstrip('\n').split('\t') for line in open(PAIR_FILE, encoding='utf-8') if line.strip()]
    for treat, ctrl in pairs:
        for g in (treat, ctrl):
            if len(cols_of.get(g, [])) != 3:
                raise ValueError(f'{g} 找不到 3 個重複樣本')

    logfc, pval, fdr = {}, {}, {}
    for treat, ctrl in pairs:
        a = logm[cols_of[treat]].to_numpy()
        b = logm[cols_of[ctrl]].to_numpy()
        fc = a.mean(1) - b.mean(1)
        p = welch_ttest(a, b)

        expressed = (tpm[cols_of[treat]].mean(1).to_numpy() >= MIN_TPM) | \
                    (tpm[cols_of[ctrl]].mean(1).to_numpy() >= MIN_TPM)
        test_mask = expressed & ~np.isnan(p)
        q = np.full(p.shape, np.nan)
        if test_mask.any():
            q[test_mask] = multipletests(p[test_mask], method='fdr_bh')[1]

        logfc[treat], pval[treat], fdr[treat] = fc, p, q

    treats = [t for t, _ in pairs]
    for data, path in ((logfc, OUT_LOGFC), (pval, OUT_P), (fdr, OUT_FDR)):
        out = pd.DataFrame(data, index=expr.index)[treats]
        out.index.name = 'gene_id'
        out.to_csv(path, sep='\t', na_rep='nan', float_format=FLOAT_FMT)
        print(f'寫出 {path}：{out.shape[0]} 基因 × {out.shape[1]} 比較')


if __name__ == '__main__':
    main()
