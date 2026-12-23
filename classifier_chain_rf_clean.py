"""
多标签 HPV 型别(干净口径版·RF 协议)—— 2026-12-15 delivered result
协议按交付版 Table S7 Notes 逐条(Explicit-protocol):
  · 基学习器 = 逐基因型随机森林 ntree = 500(Notes 1)
  · 划分 = 与单标签模型same approach分层 8:2(训练 2,723 / 内部验证 680;canonical seed-42 划分)
  · 标签 = 8 基因型 HPV52/16/58/51/39/59/18/56(≥30 全队列阳性入选)
  · CC = 25 条随机链序的链,验证集上概率平均(Notes 2);ECC = 基因型频次序链
  · 阈值 = Fixed 0.5 / Per-label OOB-Youden(Notes 3:BR 用 RF 原生 OOB 概率;
    CC/ECC 链训练前向概率,三方法口径统一)
  · Jaccard 双口径(全阴并集记 0 = sklearn zero_division=0 / 记 1)+
    行级 bootstrap 2,000(seed 123)百分位 CI + Exact match + Hamming(Notes 4)
  · S7B:逐基因型 Sens/Precision(Wilson CI)/F1/PR-AUC(按 OOB-Youden 阈值)
  · 另出每链 jaccard(Fixed 0.5,0/1)→ jaccard_comparison_clean.csv(Figure 6 数据)
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import jaccard_score, average_precision_score
from sklearn.multioutput import ClassifierChain
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler


def rf_base():
    # n_jobs=1 确定化:n_jobs=-1 的并行预测聚合浮点顺序不定,曾致 ECC 第三位
    #   小数漂移(0.0192/0.0187 互现)——单线程保证同脚本重跑逐位复现(可复现性根治)。
    return RandomForestClassifier(n_estimators=500, oob_score=True,
                                  n_jobs=1, random_state=42)


def build_preprocess(X):
    num_cols = X.select_dtypes(include="number").columns.tolist()
    cat_cols = [c for c in X.columns if c not in num_cols]
    tr = []
    if num_cols:
        tr.append(("num", StandardScaler(), num_cols))
    if cat_cols:
        tr.append(("cat", OneHotEncoder(handle_unknown="ignore", sparse_output=False), cat_cols))
    return ColumnTransformer(tr)


def full_pipe(est, X_ref):
    return Pipeline([("prep", build_preprocess(X_ref)), ("clf", est)])


def wilson(k, n, z=1.959963985):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def youden_threshold(y_true, prob):
    order = np.argsort(-prob)
    y_s = y_true[order]; p_s = prob[order]
    n_pos = y_true.sum(); n_neg = len(y_true) - n_pos
    tp = np.cumsum(y_s); fp = np.cumsum(1 - y_s)
    sens = tp / max(n_pos, 1); spec = 1 - fp / max(n_neg, 1)
    return float(p_s[int(np.argmax(sens + spec - 1))])


def per_sample_jaccard(P, T, empty_score):
    inter = (P & T).sum(axis=1).astype(float)
    union = (P | T).sum(axis=1).astype(float)
    return np.where(union == 0, float(empty_score), inter / np.maximum(union, 1))


def boot_ci(per_sample, rng, n_boot=2000):
    idx = rng.integers(0, len(per_sample), size=(n_boot, len(per_sample)))
    means = per_sample[idx].mean(axis=1)
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def reorder_chain_proba(ch, Xq):
    pp = ch.predict_proba(Xq)
    return pp[:, np.argsort(ch.named_steps["clf"].order_)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", type=Path, default=None)
    args = ap.parse_args()
    workdir = args.workdir.resolve() if args.workdir else Path(__file__).resolve().parents[1]
    inter = workdir / "intermediate_clean"
    out_py = workdir / "py_output_clean"
    out_py.mkdir(parents=True, exist_ok=True)

    cfg = json.loads((inter / "step09_config_clean.json").read_text(encoding="utf-8"))
    df = pd.read_csv(inter / cfg["multilabel_csv"])
    feat_cols = list(cfg["feature_cols"]); label_cols = list(cfg["hpv_label_cols"])
    train_ids = set(map(str, cfg["split_train_ids"]))
    is_train = df["ID"].astype(str).isin(train_ids).values

    X = df[feat_cols].copy()
    for c in X.columns:
        if str(X[c].dtype) not in ("int64", "float64", "int32", "float32"):
            X[c] = X[c].astype(str)
    Y = df[label_cols].astype(int).values
    X_tr, Y_tr, X_te, Y_te = X[is_train], Y[is_train], X[~is_train], Y[~is_train]
    print(f"canonical split: train={len(X_tr)} test={len(X_te)} labels={len(label_cols)}")

    prev_desc = list(np.argsort(-Y_tr.mean(axis=0)))
    disp = {c: "HPV" + c.split("_")[1] for c in label_cols}
    print("ECC 链序(训练患病率降序):", " > ".join(disp[label_cols[j]] for j in prev_desc))

    # ---- BR:8 个独立 RF(训练 OOB = 逐标签概率)----
    print("BR 拟合中…", flush=True)
    br_oof = np.zeros_like(Y_tr, dtype=float); br_te = np.zeros_like(Y_te, dtype=float)
    for j in range(len(label_cols)):
        rfc = full_pipe(rf_base(), X_tr).fit(X_tr, Y_tr[:, j])
        br_oof[:, j] = rfc.named_steps["clf"].oob_decision_function_[:, 1]
        br_te[:, j] = rfc.predict_proba(X_te)[:, 1]

    # ---- CC:25 条随机链(RF 基学习器;验证概率平均;训练前向概率)----
    print("CC 25 链拟合中…", flush=True)
    cc_train_parts, cc_test_parts, chain_js = [], [], []
    for i in range(25):
        ch = full_pipe(ClassifierChain(rf_base(), order="random", random_state=i), X_tr)
        ch.fit(X_tr, Y_tr)
        p_tr = ch.predict_proba(X_tr)
        p_te = reorder_chain_proba(ch, X_te)
        cc_train_parts.append(p_tr); cc_test_parts.append(p_te)
        chain_js.append(float(jaccard_score(Y_te, ch.predict(X_te), average="samples", zero_division=0)))
        print(f"  chain {i+1}/25 jaccard={chain_js[-1]:.6f}", flush=True)
    cc_tr_prob = np.mean(cc_train_parts, axis=0)
    cc_te_prob = np.mean(cc_test_parts, axis=0)
    # ---- ECC:基因型频次序单链 ----
    print("ECC 拟合中…", flush=True)
    ecc = full_pipe(ClassifierChain(rf_base(), order=prev_desc), X_tr)
    ecc.fit(X_tr, Y_tr)
    ecc_tr_prob = ecc.predict_proba(X_tr)
    ecc_te_prob = reorder_chain_proba(ecc, X_te)

    # ---- 阈值(BR:OOB;CC/ECC:训练前向概率)----
    thr = {"BR": {}, "CC": {}, "ECC": {}}
    prob_tr = {"BR": br_oof, "CC": cc_tr_prob, "ECC": ecc_tr_prob}
    prob_te = {"BR": br_te, "CC": cc_te_prob, "ECC": ecc_te_prob}
    for m in thr:
        for j, lab in enumerate(label_cols):
            thr[m][lab] = youden_threshold(Y_tr[:, j], prob_tr[m][:, j])
    print("OOB-Youden 阈值:", json.dumps(thr, indent=1))

    # ---- 补落盘:25 单链 OOB-Youden 口径 Jaccard 明细(Figure 6 柱数据;
    #      与交付版 gen_fig6_s7.py"图=表对榫"口径一致)——只加输出,零随机/逻辑改动 ----
    chain_oob_rows = []
    for i, p_te_i in enumerate(cc_test_parts):
        pred_i = (p_te_i >= np.array([thr["CC"][lab] for lab in label_cols])).astype(int)
        chain_oob_rows.append(float(jaccard_score(Y_te, pred_i, average="samples", zero_division=0)))
        print(f"  chain {i+1}/25 OOB-Youden J0={chain_oob_rows[-1]:.6f}", flush=True)
    pd.DataFrame({"model": [f"Chain_{i+1}" for i in range(25)],
                  "jaccard_oob": chain_oob_rows}).to_csv(
        out_py / "chain_oob_jaccard_clean.csv", index=False)

    rng = np.random.default_rng(123)
    spec_rows = [("Independent labels (BR)", "BR"), ("CC (average of 25 random-order chains)", "CC"),
                 ("ECC (genotype-frequency-order chain)", "ECC")]
    a_rows = []
    for name, key in spec_rows:
        for thr_name, P in [("Fixed 0.5", (prob_te[key] >= 0.5).astype(int)),
                            ("Per-label OOB-Youden",
                             (prob_te[key] >= np.array([thr[key][l] for l in label_cols])).astype(int))]:
            j0 = per_sample_jaccard(P, Y_te, 0.0); j1 = per_sample_jaccard(P, Y_te, 1.0)
            em = (P == Y_te).all(axis=1).astype(float)
            hm = (P != Y_te).mean(axis=1)
            lo0, hi0 = boot_ci(j0, rng); lo1, hi1 = boot_ci(j1, rng)
            a_rows.append(dict(Method=name, Threshold=thr_name, Jaccard0=j0.mean(),
                               J0lo=lo0, J0hi=hi0, Jaccard1=j1.mean(), J1lo=lo1, J1hi=hi1,
                               Exact=em.mean(), Hamming=hm.mean()))
    Pneg = np.zeros_like(Y_te)
    Prand = (np.random.default_rng(123).random(size=Y_te.shape) < Y_tr.mean(axis=0)).astype(int)
    for name, P in [("Baseline: all-negative", Pneg),
                    ("Baseline: random at training prevalence", Prand)]:
        j0 = per_sample_jaccard(P, Y_te, 0.0); j1 = per_sample_jaccard(P, Y_te, 1.0)
        em = (P == Y_te).all(axis=1).astype(float)
        hm = (P != Y_te).mean(axis=1)
        lo0, hi0 = boot_ci(j0, rng); lo1, hi1 = boot_ci(j1, rng)
        a_rows.append(dict(Method=name, Threshold="—", Jaccard0=j0.mean(),
                           J0lo=lo0, J0hi=hi0, Jaccard1=j1.mean(), J1lo=lo1, J1hi=hi1,
                           Exact=em.mean(), Hamming=hm.mean()))
    pd.DataFrame(a_rows).to_csv(out_py / "S7A_metrics_clean.csv", index=False)

    # ---- Figure 6 数据(每链 0/1 Fixed 0.5)----
    pd.DataFrame({"model": ["OneVsRest"] + [f"Chain_{i+1}" for i in range(25)] + ["Chain_Ensemble_mean_thr0.5"],
                  "jaccard_samples": [float(jaccard_score(Y_te, (br_te >= 0.5).astype(int),
                                                          average="samples", zero_division=0))] + chain_js +
                                     [float(jaccard_score(Y_te, (cc_te_prob >= 0.5).astype(int),
                                                          average="samples", zero_division=0))]}).to_csv(
        out_py / "jaccard_comparison_clean.csv", index=False)

    # ---- S7B(按 Per-label OOB-Youden)----
    b_rows = []
    for name, key in spec_rows:
        P = (prob_te[key] >= np.array([thr[key][l] for l in label_cols])).astype(int)
        for j, lab in enumerate(label_cols):
            t, q = Y_te[:, j], P[:, j]
            tp = int(((t == 1) & (q == 1)).sum()); fp = int(((t == 0) & (q == 1)).sum())
            fn = int(((t == 1) & (q == 0)).sum())
            sens = tp / (tp + fn) if (tp + fn) else 0.0
            prec = tp / (tp + fp) if (tp + fp) else 0.0
            f1 = 2 * prec * sens / (prec + sens) if (prec + sens) else 0.0
            slo, shi = wilson(tp, tp + fn); plo, phi = wilson(tp, tp + fp)
            b_rows.append(dict(Method=key, Genotype=disp[lab], ValPos=int(t.sum()),
                               Sens=sens, SensLo=slo, SensHi=shi,
                               Prec=prec, PrecLo=plo, PrecHi=phi, F1=f1,
                               PRAUC=average_precision_score(t, prob_te[key][:, j])))
    pd.DataFrame(b_rows).to_csv(out_py / "S7B_genotype_clean.csv", index=False)

    (out_py / "chain_metrics_clean.json").write_text(json.dumps(dict(
        n_train=len(X_tr), n_test=len(X_te), n_labels=len(label_cols),
        hpv_label_cols=label_cols, base_learner="RandomForest ntree=500",
        thresholds=thr), indent=2, ensure_ascii=False), encoding="utf-8")
    print("完成:S7A/S7B/jaccard_comparison →", out_py)


if __name__ == "__main__":
    main()
