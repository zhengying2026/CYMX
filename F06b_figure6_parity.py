# -*- coding: utf-8 -*-
"""
F06b_figure6_parity.py —— Figure 6 交付版same approach重制
背景:交付版(投稿文件11.11)Fig 6 的真实母本 = 第一次返修/翻译工作/gen_fig6_s7.py
  ("数值直接读自投稿用 Table S7 xlsx,保证图=表逐一对榫"),其特征 = ①柱值 =
  S7A OOB-Youden 口径(BR 0.0147/25 链/Ensemble 0.0106)+ ②Independent 与
  Ensemble 两根柱带 bootstrap CI 黑色误差条。此前 F06 复刻错了母本(复刻 1.0
  时代 classifier_chain_hpv.py 绘图段:无误差条、口径为 Fixed-0.5 samples)。
本版 = 交付版逻辑 × 干净链数据:
  Independent = S7A BR@OOB J0 + CI;Chain 1–25 = chain_oob_jaccard_clean.csv
  (classifier_chain_rf_clean.py 新落盘的单链 OOB-J0 明细);
  Ensemble = S7A CC@OOB J0 + CI。版式verbatim logic(红/蓝/绿、alpha 0.5、无网格、
  误差条黑线、ylim min*0.9~max*1.1、figsize 0.35*(2+N))。
落位:覆盖 delivered result/Figures/Figure 6(pdf+png+tif)。
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parents[2]   # project-tree root (adjust here if the analysis tree lives elsewhere)
PY = BASE / "222" / "Step09_GenotypeAnalysis" / "py_output_clean"
OUT = BASE / "result" / "Figures"


def main() -> None:
    s7a = list(csv.DictReader(open(PY / "S7A_metrics_clean.csv", newline="", encoding="utf-8")))
    oob = {r["Threshold"]: r for r in s7a if r["Method"].startswith("Independent")}[  "Per-label OOB-Youden"]
    cc = {r["Threshold"]: r for r in s7a if r["Method"].startswith("CC")}[  "Per-label OOB-Youden"]

    ind_v = float(oob["Jaccard0"]); ind_lo = float(oob["J0lo"]); ind_hi = float(oob["J0hi"])
    ens_v = float(cc["Jaccard0"]); ens_lo = float(cc["J0lo"]); ens_hi = float(cc["J0hi"])

    chains = []
    with open(PY / "chain_oob_jaccard_clean.csv", newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            chains.append((int(row["model"].split("_")[1]), float(row["jaccard_oob"])))
    chains.sort()
    chain_v = [v for _, v in chains]

    names = ["Independent"] + [f"Chain {i}" for i, _ in chains] + ["Ensemble"]
    scores = [ind_v] + chain_v + [ens_v]
    n_chains = len(chain_v)
    x_pos = np.arange(len(names))
    colors = ["r"] + ["b"] * n_chains + ["g"]

    y_min = min(scores) * 0.9
    y_max = max(scores) * 1.1
    fig_w = max(7.0, 0.35 * (2 + n_chains))
    fig, ax = plt.subplots(figsize=(fig_w, 4))
    ax.set_title("Classifier Chain Ensemble Performance Comparison")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(names, rotation=90)
    ax.set_ylabel("Jaccard Similarity Score")
    ax.set_ylim([y_min, y_max])
    ax.bar(x_pos, scores, alpha=0.5, color=colors)
    # 交付版same approach:Independent 与 Ensemble 两根误差条(bootstrap 2,000 CI,黑线)
    ax.errorbar([0], [ind_v], yerr=[[ind_v - ind_lo], [ind_hi - ind_v]],
                ecolor="k", capsize=3, capthick=1.2, elinewidth=1.2)
    ax.errorbar([len(names) - 1], [ens_v], yerr=[[ens_v - ens_lo], [ens_hi - ens_v]],
                ecolor="k", capsize=3, capthick=1.2, elinewidth=1.2)
    plt.tight_layout()

    pdf = OUT / "Figure 6. classifier chain jaccard bar.pdf"
    fig.savefig(pdf)
    fig.savefig(OUT / "Figure 6. classifier chain jaccard bar.png", dpi=150)
    import subprocess
    subprocess.run(["pdftoppm", "-tiff", "-r", "300", "-singlefile", str(pdf),
                    str(pdf)[:-4]], check=False)
    tiffp = OUT / "Figure 6. classifier chain jaccard bar.tiff"
    if tiffp.exists():
        tiffp.rename(OUT / "Figure 6. classifier chain jaccard bar.tif")
    plt.close(fig)
    print(f" Independent={ind_v:.4f} CI=({ind_lo:.4f},{ind_hi:.4f}) | "
          f"Ensemble={ens_v:.4f} CI=({ens_lo:.4f},{ens_hi:.4f}) | "
          f"25 链 OOB min={min(chain_v):.4f} max={max(chain_v):.4f}")
    print("saved:", pdf)


if __name__ == "__main__":
    main()
