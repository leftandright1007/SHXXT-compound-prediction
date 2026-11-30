# 01g_flowcell_from_readnames.py — 由 DRAGEN 的 Chimeric.out.junction（純文字）讀 read 名稱，
# 統計每個 231 樣本的 儀器:run:flowcell:lane 組成。只讀文字檔，不讀 BAM／FASTQ。
# 用法：python -I 01g_flowcell_from_readnames.py <NSR26150 資料夾> <輸出 csv>
# 注意：只涵蓋嵌合比對的 reads（每樣本約 70 萬–400 萬條），比例是近似值。
import os, sys, csv, collections

root, out_csv = sys.argv[1], sys.argv[2]
rows = []
for s in sorted(d for d in os.listdir(root) if d.startswith("231-")):
    f = os.path.join(root, s, f"{s}.Chimeric.out.junction")
    c = collections.Counter()
    with open(f, "r", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("chr_donorA"):
                continue
            p = line.split("\t")
            if len(p) >= 10:
                c[tuple(p[9].split(":")[:4])] += 1
    n = sum(c.values())
    for (inst, run, fc, lane), k in sorted(c.items()):
        rows.append([s, inst, run, fc, lane, k, round(100 * k / n, 1)])
    print(s, n, dict(c), flush=True)

os.makedirs(os.path.dirname(out_csv), exist_ok=True)
with open(out_csv, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["sample", "instrument", "run", "flowcell", "lane", "n_chimeric_reads", "pct_of_sample"])
    w.writerows(rows)
