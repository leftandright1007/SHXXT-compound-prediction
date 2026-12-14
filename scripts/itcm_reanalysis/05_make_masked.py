"""
v4 的 log2FC 遮罩表：只顯示 FDR 顯著的數值（2026-11-25）

在專案根目錄執行：python scripts/05_make_masked.py
（需先跑完 02_limma.R loess 與 03_qc_report.py；摘要表會讀 QC 表的藥名與標記）
注意：本表依 v4 FDR 遮罩，v4 的顯著性因組層級技術變異而高估，見說明文件第 10.2、12 節。

輸出：results/v4_limma_loess/masked/
  ITCM_log2FC_FDR0.05_v4_limma_loess.txt   FDR < 0.05 的格子顯示 log2FC，其餘留空
  ITCM_log2FC_FDR0.01_v4_limma_loess.txt   FDR < 0.01 的格子顯示 log2FC，其餘留空
  ITCM_log2FC_FDR0.05_FC0.585_v4_limma_loess.txt   FDR < 0.05 且 |log2FC| > 0.585（1.5 倍）
  ITCM_log2FC_FDR0.01_FC0.585_v4_limma_loess.txt   FDR < 0.01 且 |log2FC| > 0.585（1.5 倍）
  masked_summary_v4_limma_loess.txt        每個藥物在各門檻下的顯著基因數（上升、下降）

格式與其他結果檔相同：第一欄 gene_id，之後 496 欄（處理組代號，順序同 test_control_id.txt）。
留空代表「未達門檻」或「表現量太低未檢定」。
"""
import os
import pandas as pd

V = 'v4_limma_loess'
FC = f'results/{V}/ITCM_log2FC_{V}.txt'
FDR = f'results/{V}/ITCM_FDR_{V}.txt'
QC = 'results/qc/ITCM_QC_per_drug.txt'
OUT_DIR = f'results/{V}/masked'
# (FDR 門檻, |log2FC| 門檻)；|log2FC| 門檻為 None 表示不限制
THRESHOLDS = [(0.05, None), (0.01, None), (0.05, 0.585), (0.01, 0.585)]


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    fc = pd.read_csv(FC, sep='\t', index_col=0)
    q = pd.read_csv(FDR, sep='\t', index_col=0)
    assert fc.index.equals(q.index) and fc.columns.equals(q.columns)

    qc = pd.read_csv(QC, sep='\t', encoding='utf-8-sig').set_index('treat')
    summary = qc.loc[fc.columns, ['NO', 'Name_ENG', 'Name_CHN', 'control']].copy()

    for thr, fcmin in THRESHOLDS:
        sig = q < thr                      # nan 比較結果為 False -> 留空
        tag = f'FDR{thr}'
        if fcmin is not None:
            sig = sig & (fc.abs() > fcmin)
            tag += f'_FC{fcmin}'
        masked = fc.where(sig)
        path = f'{OUT_DIR}/ITCM_log2FC_{tag}_{V}.txt'
        masked.to_csv(path, sep='\t', na_rep='', float_format='%.6g')
        up, down = (sig & (fc > 0)).sum(), (sig & (fc < 0)).sum()
        summary[f'n_sig_{tag}'] = sig.sum()
        summary[f'n_up_{tag}'] = up
        summary[f'n_down_{tag}'] = down
        print(f'寫出 {path}：顯示 {int(sig.values.sum()):,} 格（{sig.values.mean():.1%}），'
              f'每個藥物顯著基因數中位數 {int(sig.sum().median())}，'
              f'0 個顯著基因的藥物 {int((sig.sum() == 0).sum())} 個')

    summary['flags'] = qc.loc[fc.columns, 'flags'].fillna('')
    summary.index.name = 'treat'
    summary.reset_index().to_csv(f'{OUT_DIR}/masked_summary_{V}.txt', sep='\t', index=False,
                                 encoding='utf-8-sig')
    print(f'寫出 {OUT_DIR}/masked_summary_{V}.txt')


if __name__ == '__main__':
    main()
