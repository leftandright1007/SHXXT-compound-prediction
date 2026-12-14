"""
同化合物跨批次重現性檢查（v4 moderated t）（2026-11-25）

目的
  v4 每個比較約有 30% 的基因 FDR < 0.05。這支程式檢查：同一個化合物在「不同批次、
  不同對照組」各做一次時，兩次的基因變化排序是否一致。
  如果一致性明顯高於「同樣兩個批次、不同藥物」的隨機配對，代表 v4 抓到的訊號
  可以跨批次重現，不只是共用對照組或批次造成的雜訊。

在專案根目錄執行：
  python scripts/06_same_compound_check.py
（需先跑完 02_limma.R loess）

可用參數改路徑：
  --modt  results/v4_limma_loess/ITCM_modT_v4_limma_loess.txt
  --meta  data/metadata.txt
  --out   results/qc/same_compound_check_v4.txt
（Python 套件：numpy、pandas；每次約 1–2 分鐘）

方法
  1. 只用 496 個比較都有 moderated t 的基因（約 10,700 個），每個比較用同一組基因。
  2. 每兩個比較之間計算 modT 的 Spearman 相關。
  3. 對每一對同化合物（A 在批次 X、B 在批次 Y），以「批次 X 的所有藥物 × 批次 Y 的
     所有藥物」（排除 A、B 本身）作為對照分佈，計算這一對的百分位與 z 分數。
     用同樣兩個批次當對照，可以排除「這兩個批次本來就比較像」的影響。
  4. 另外計算 top-N 重疊：兩邊 |modT| 最大的 N 個基因中，方向相同的比例（Jaccard）。
  5. 附帶整體摘要：同批次配對 vs 跨批次配對的相關中位數，用來估計共用對照組造成的
     相關有多大（說明文件第 11 節第 3 點）。
  6. 批次共有訊號：對每個藥物，用同批次「其他藥物」modT 的中位數當作批次共有訊號
     （leave-one-out），計算它能解釋這個藥物 modT 變異的比例（R²）。
  7. 扣除批次共有訊號後（藥物 modT − 同批次其他藥物 modT 中位數），
     再做一次步驟 3 的同化合物比較，欄位前綴 centered_。

輸出
  results/qc/same_compound_check_v4.txt   同化合物配對的結果
  results/qc/batch_shared_signal_v4.txt   每個藥物的批次共有訊號 R²

解讀限制
  - 藥物本身沒活性時，兩次都只有雜訊，相關低是預期的，不能據此否定 v4。
    所以輸出也列出每個比較的「|modT| > 5 的基因數」作為活性的粗略指標（不是 FDR）。
  - 鹽類不同（例如 Liensinine 與其高氯酸鹽）、立體異構物或濃度不同，
    都可能讓兩次結果本來就不完全一樣。
  - 配對清單來自 metadata 名稱的人工判讀，標為「待確認」的配對需要核對化合物身分。
"""
import argparse
import os

import numpy as np
import pandas as pd

# 同化合物配對：(處理組 A, 處理組 B, 說明, 確定程度)
PAIRS = [
    ('S7S2',   'S16S19', 'Liensinine / Liensinine diperchlorate', '同成分，不同鹽類'),
    ('S16S22', 'S17S12', 'Hyoscyamine / Hyoscyamine sulfate hydrate', '同成分，不同鹽類'),
    ('S8S4',   'S17S25', 'Germacrone / cis,trans-Germacrone', '同成分（命名不同）'),
    ('S2S9',   'S6S8',   '1,3-O-Dicaffeoylquinic acid / Cynarin', '待確認是否同一化合物'),
    ('S5S12',  'S14S6',  'endo-Borneol / (-)-Borneol', '可能為鏡像異構物，待確認'),
]
TOP_N = 200          # top-N 重疊用的基因數
ACTIVE_T = 5         # 粗略活性指標：|modT| > ACTIVE_T 的基因數


def spearman_matrix(df):
    """df: 基因 × 比較（無缺值）。回傳比較 × 比較的 Spearman 相關矩陣。"""
    r = df.rank(axis=0).to_numpy()
    r = (r - r.mean(0)) / r.std(0)
    return pd.DataFrame(r.T @ r / r.shape[0], index=df.columns, columns=df.columns)


def top_overlap(a, b, n):
    """兩個 modT 向量：|t| 最大的 n 個基因，依方向分開後的 Jaccard。"""
    def topset(x):
        idx = x.abs().nlargest(n).index
        return {(g, np.sign(x[g])) for g in idx}
    sa, sb = topset(a), topset(b)
    return len(sa & sb) / len(sa | sb)


def pair_vs_null(cor, cols, batch, a, b):
    """同化合物配對 (a, b) 與「同樣兩個批次的其他藥物配對」比較。"""
    gx = [c for c in cols if batch[c] == batch[a] and c not in (a, b)]
    gy = [c for c in cols if batch[c] == batch[b] and c not in (a, b)]
    null = cor.loc[gx, gy].to_numpy().ravel()
    r = float(cor.loc[a, b])
    return {
        'spearman': round(r, 3),
        'null_median': round(float(np.median(null)), 3),
        'null_p95': round(float(np.percentile(null, 95)), 3),
        'percentile': round(float((null < r).mean() * 100), 1),
        'z': round(float((r - null.mean()) / null.std()), 2),
        'n_null_pairs': len(null),
    }


def batch_signal(common, batch):
    """回傳 (每個藥物的 R², 扣除批次共有訊號後的 modT)。"""
    r2, centered = {}, {}
    for c in common.columns:
        others = [x for x in common.columns if batch[x] == batch[c] and x != c]
        prof = common[others].median(axis=1)
        r2[c] = float(np.corrcoef(common[c], prof)[0, 1] ** 2)
        centered[c] = common[c] - prof
    return pd.Series(r2), pd.DataFrame(centered)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--modt', default='results/v4_limma_loess/ITCM_modT_v4_limma_loess.txt')
    ap.add_argument('--meta', default='data/metadata.txt')
    ap.add_argument('--out', default='results/qc/same_compound_check_v4.txt')
    args = ap.parse_args()
    os.makedirs(os.path.dirname(args.out) or '.', exist_ok=True)

    modt = pd.read_csv(args.modt, sep='\t', index_col=0)
    md = pd.read_csv(args.meta, sep='\t', encoding='utf-8')
    treat = md.iloc[:, 5].astype(str).str.strip()
    ctrl = md.iloc[:, 6].astype(str).str.strip()
    batch = pd.Series(ctrl.values, index=treat.values)      # 處理組 -> 對照組（= 批次）
    name = pd.Series(md['Name(ENG)'].values, index=treat.values)

    common = modt.dropna(axis=0, how='any')
    print(f'使用 {len(common)} 個所有比較都有 modT 的基因')
    cor = spearman_matrix(common)

    # ---- 整體：同批次 vs 跨批次 ----
    cols = list(common.columns)
    b = batch.reindex(cols).to_numpy()
    iu = np.triu_indices(len(cols), 1)
    same = b[iu[0]] == b[iu[1]]
    vals = cor.to_numpy()[iu]
    print(f'同批次配對 Spearman 中位數 {np.median(vals[same]):.3f}（{same.sum()} 對）；'
          f'跨批次配對 {np.median(vals[~same]):.3f}（{(~same).sum()} 對）')

    # ---- 批次共有訊號 ----
    r2, centered = batch_signal(common, batch)
    cor_c = spearman_matrix(centered)
    vals_c = cor_c.to_numpy()[iu]
    print(f'每個藥物 modT 被批次共有訊號解釋的 R²：中位數 {r2.median():.3f}，'
          f'四分位 {r2.quantile(.25):.3f}–{r2.quantile(.75):.3f}')
    print(f'扣除批次共有訊號後：同批次 Spearman 中位數 {np.median(vals_c[same]):.3f}；'
          f'跨批次 {np.median(vals_c[~same]):.3f}')
    r2_out = pd.DataFrame({'treat': r2.index, 'name_ENG': name.reindex(r2.index).values,
                           'control': batch.reindex(r2.index).values,
                           'batch_R2': r2.round(3).values})
    r2_path = os.path.join(os.path.dirname(args.out) or '.', 'batch_shared_signal_v4.txt')
    r2_out.to_csv(r2_path, sep='\t', index=False, encoding='utf-8-sig')
    print('各批次 R² 中位數：', r2.groupby(batch.reindex(r2.index)).median().round(2)
          .sort_values().to_dict())

    # ---- 同化合物配對 ----
    active = (common.abs() > ACTIVE_T).sum()
    rows = []
    for a, bb, desc, cert in PAIRS:
        if a not in cor.index or bb not in cor.index:
            print(f'略過 {a}/{bb}：不在 modT 檔中')
            continue
        if batch[a] == batch[bb]:
            print(f'注意 {a}/{bb} 在同一批次，不是跨批次比較')
        row = {'treat_A': a, 'treat_B': bb, 'description': desc, 'certainty': cert,
               'name_A': name.get(a), 'name_B': name.get(bb),
               'batch_A': batch[a], 'batch_B': batch[bb]}
        row.update(pair_vs_null(cor, cols, batch, a, bb))
        row[f'top{TOP_N}_jaccard'] = round(top_overlap(common[a], common[bb], TOP_N), 3)
        row.update({f'centered_{k}': v for k, v in
                    pair_vs_null(cor_c, cols, batch, a, bb).items() if k != 'n_null_pairs'})
        row.update({f'nAbsT>{ACTIVE_T}_A': int(active[a]), f'nAbsT>{ACTIVE_T}_B': int(active[bb]),
                    'batch_R2_A': round(r2[a], 3), 'batch_R2_B': round(r2[bb], 3)})
        rows.append(row)

    res = pd.DataFrame(rows)
    res.to_csv(args.out, sep='\t', index=False, encoding='utf-8-sig')
    show = ['treat_A', 'treat_B', 'spearman', 'null_median', 'null_p95', 'percentile',
            'centered_spearman', 'centered_percentile', f'top{TOP_N}_jaccard',
            f'nAbsT>{ACTIVE_T}_A', f'nAbsT>{ACTIVE_T}_B', 'batch_R2_A', 'batch_R2_B']
    with pd.option_context('display.width', 250, 'display.max_columns', 30):
        print(res[show].to_string(index=False))
    print(f'\n寫出 {args.out}\n寫出 {r2_path}')


if __name__ == '__main__':
    main()
