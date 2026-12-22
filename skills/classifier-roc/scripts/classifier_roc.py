#!/usr/bin/env python3
"""Two-class classifiers on protein abundance with cross-validation, ROC and single-marker AUROC.

Classifiers are scikit-learn's (logistic regression, random forest, support vector machine,
k-nearest neighbours). Missing-value filling, scaling and feature elimination are fitted on
the training part of every split only, so the test part never leaks into them.

The single-marker statistics are written here:
  AUROC as the Mann-Whitney statistic U / (n1 n2), ties counted half
    (Hanley & McNeil, Radiology 1982, 143:29);
  percentile bootstrap interval, resampling within each class
    (Efron & Tibshirani, An Introduction to the Bootstrap, 1993);
  label-permutation p-value with the +1 correction
    (Phipson & Smyth, Stat Appl Genet Mol Biol 2010, 9:39).
"""

import argparse
import json
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import RFE
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, cohen_kappa_score, precision_recall_curve, roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedKFold, StratifiedShuffleSplit
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from statsmodels.stats.multitest import multipletests

MODELS = ["logistic_l1", "logistic_l2", "random_forest", "svm", "knn"]
COLOURS = ["#2a6fbb", "#c8443c", "#3f8f5a", "#8a5fb0", "#c98a1b"]
GRID = np.linspace(0, 1, 101)


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def words(values):
    """One list from values given apart or joined by commas."""
    return [v.strip() for item in values or [] for v in str(item).split(",") if v.strip()]


def pipeline(model, args, seed, n_features):
    weight = "balanced" if args.balanced else None
    if model == "logistic_l1":
        last = LogisticRegression(l1_ratio=1.0, solver="liblinear", C=args.regularization, class_weight=weight, max_iter=2000, random_state=seed)
    elif model == "logistic_l2":
        last = LogisticRegression(C=args.regularization, class_weight=weight, max_iter=2000)
    elif model == "random_forest":
        last = RandomForestClassifier(n_estimators=args.n_estimators, class_weight=weight, random_state=seed, n_jobs=1)
    elif model == "svm":
        last = SVC(kernel=args.svm_kernel, C=args.regularization, class_weight=weight)
    else:
        last = KNeighborsClassifier(n_neighbors=args.n_neighbors)
    steps = [("fill", SimpleImputer(strategy="median", keep_empty_features=True)), ("scale", StandardScaler())]
    if 0 < args.rfe_features < n_features:
        # k-nearest neighbours and a non-linear SVM rank no features, so L2 logistic regression does the ranking for every model.
        steps.append(("rfe", RFE(LogisticRegression(max_iter=2000), n_features_to_select=args.rfe_features, step=0.2)))
    return Pipeline(steps + [("model", last)])


def fit_and_score(model, args, seed, x_train, y_train, x_test):
    """Fit on the training part. Returns (score, predicted class, importance, coefficient, kept) for the test part and features."""
    pipe = pipeline(model, args, seed, x_train.shape[1])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pipe.fit(x_train, y_train)
        last = pipe.named_steps["model"]
        score = pipe.predict_proba(x_test)[:, 1] if hasattr(last, "predict_proba") else pipe.decision_function(x_test)
        predicted = pipe.predict(x_test)
    kept = pipe.named_steps["rfe"].support_ if "rfe" in pipe.named_steps else np.ones(x_train.shape[1], bool)
    importance, coefficient = np.full(x_train.shape[1], np.nan), np.full(x_train.shape[1], np.nan)
    if hasattr(last, "coef_"):
        coefficient[kept] = np.ravel(last.coef_)
        coefficient[~kept] = 0.0
        importance = np.abs(coefficient)
    elif hasattr(last, "feature_importances_"):
        importance[kept] = last.feature_importances_
        importance[~kept] = 0.0
    return score, predicted, importance, coefficient, kept


def metrics(y, score, predicted):
    tp, tn = int(((predicted == 1) & (y == 1)).sum()), int(((predicted == 0) & (y == 0)).sum())
    fp, fn = int(((predicted == 1) & (y == 0)).sum()), int(((predicted == 0) & (y == 1)).sum())
    sensitivity, specificity = tp / (tp + fn), tn / (tn + fp)
    return {"accuracy": (tp + tn) / len(y), "sensitivity": sensitivity, "specificity": specificity,
            "balanced_accuracy": (sensitivity + specificity) / 2, "auroc": roc_auc_score(y, score),
            "average_precision": average_precision_score(y, score), "kappa": cohen_kappa_score(y, predicted)}


def curves(y, score):
    """ROC and precision-recall curves on a common grid, so that curves of several splits can be averaged."""
    fpr, tpr, _ = roc_curve(y, score)
    precision, recall, _ = precision_recall_curve(y, score)
    roc = np.interp(GRID, fpr, tpr)
    roc[0] = 0.0                      # the curve starts at the origin; interp would take the top of the first step
    return roc, np.interp(GRID, recall[::-1], precision[::-1])


def auc_from_ranks(rank_sum, n_pos, n_neg):
    return (rank_sum - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)


def single_marker(x, y, rng, n_bootstrap, n_permutations):
    """AUROC of one protein for the positive class, its bootstrap interval and label-permutation p."""
    have = np.isfinite(x)
    x, y = x[have], y[have]
    n_pos, n_neg = int(y.sum()), int((~y).sum())
    out = {"n_positive": n_pos, "n_negative": n_neg, "auroc": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p_value": np.nan}
    if n_pos < 2 or n_neg < 2:
        return out
    ranks = rankdata(x)
    out["auroc"] = auc = auc_from_ranks(ranks[y].sum(), n_pos, n_neg)
    if n_bootstrap > 0:
        # Resample within each class; the first n_pos columns of every resample are the positives.
        drawn = np.hstack([rng.choice(x[y], (n_bootstrap, n_pos)), rng.choice(x[~y], (n_bootstrap, n_neg))])
        boot = auc_from_ranks(rankdata(drawn, axis=1)[:, :n_pos].sum(axis=1), n_pos, n_neg)
        out["ci_low"], out["ci_high"] = np.percentile(boot, [2.5, 97.5])
    if n_permutations > 0:
        shuffled = np.argsort(rng.random((n_permutations, len(x))), axis=1)[:, :n_pos]     # which samples are called positive
        null = auc_from_ranks(ranks[shuffled].sum(axis=1), n_pos, n_neg)
        out["p_value"] = (1 + (np.abs(null - 0.5) >= abs(auc - 0.5) - 1e-12).sum()) / (n_permutations + 1)
    return out


def draw(path, table, x, y, labels, baseline, xlabel, ylabel, title):
    fig, ax = plt.subplots(figsize=(4.8, 4.6))
    for colour, (model, part) in zip(COLOURS, table.groupby("model", sort=False)):
        ax.plot(part[x], part[y], color=colour, lw=1.8, label=labels[model])
        ax.fill_between(part[x], (part[y] - part[y + "_sd"]).clip(0, 1), (part[y] + part[y + "_sd"]).clip(0, 1), color=colour, alpha=0.15, lw=0)
    ax.plot(*baseline, color="#999999", lw=1, ls="--")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="lower right" if y == "tpr" else "lower left")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Two-class classifier with cross-validation, ROC and single-marker AUROC")
    parser.add_argument("--input", required=True, help="Abundance matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--group_dict", required=True, help='JSON with two classes: {"control": ["s1","s2"], "case": ["s3","s4"]}')
    parser.add_argument("--positive_class", default=None, help="The class counted as positive (default: the second in --group_dict)")
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns, space-separated; those that exist are used")
    parser.add_argument("--models", nargs="+", default=["logistic_l2"], help=f"One or more of: {', '.join(MODELS)}")
    parser.add_argument("--cv", default="repeated_kfold", choices=["repeated_kfold", "monte_carlo"])
    parser.add_argument("--n_splits", type=int, default=5, help="repeated_kfold: number of folds")
    parser.add_argument("--n_repeats", type=int, default=10, help="Repeats of the k-fold, or number of random splits for monte_carlo")
    parser.add_argument("--test_fraction", type=float, default=0.3, help="monte_carlo: share of samples held out in each split")
    parser.add_argument("--holdout_fraction", type=float, default=0.0, help="Set this share of samples aside as a test set that the cross-validation never sees")
    parser.add_argument("--rfe_features", type=int, default=0, help="Recursive feature elimination down to this many proteins inside each split (0: off)")
    parser.add_argument("--features", nargs="+", default=None, help="Use only these proteins (by any identifier column) as the panel")
    parser.add_argument("--max_missing_fraction", type=float, default=0.5, help="Drop proteins missing in more than this share of samples")
    parser.add_argument("--regularization", type=float, default=1.0, help="C of logistic regression and SVM (smaller is stronger)")
    parser.add_argument("--svm_kernel", default="linear", choices=["linear", "rbf"])
    parser.add_argument("--n_estimators", type=int, default=500, help="Trees in the random forest")
    parser.add_argument("--n_neighbors", type=int, default=5, help="k of k-nearest neighbours")
    parser.add_argument("--balanced", action="store_true", help="Weight classes by inverse frequency (logistic regression, random forest, SVM)")
    parser.add_argument("--skip_single_marker", action="store_true", help="Do not compute the per-protein AUROC table")
    parser.add_argument("--n_bootstrap", type=int, default=1000, help="Bootstrap resamples for the single-marker AUROC interval (0: none)")
    parser.add_argument("--n_permutations", type=int, default=1000, help="Label permutations for the single-marker p-value (0: none)")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    table = read_table(args.input)
    table.columns = [str(c) for c in table.columns]
    try:
        groups = json.loads(args.group_dict) if args.group_dict.lstrip().startswith("{") else json.loads(Path(args.group_dict).read_text(encoding="utf-8"))
    except (OSError, ValueError) as e:
        sys.exit(f"Error: --group_dict is not JSON like {{\"control\": [\"s1\", \"s2\"], \"case\": [\"s3\", \"s4\"]}}: {e}")
    if not isinstance(groups, dict) or len(groups) != 2:
        sys.exit(f"Error: --group_dict must name exactly two classes, got {len(groups) if isinstance(groups, dict) else 'something that is not a mapping'}"
                 f"{': ' + ', '.join(groups) if isinstance(groups, dict) else ''}")
    groups = {str(k): [str(s) for s in v] for k, v in groups.items()}
    negative, positive = list(groups)
    if args.positive_class is not None:
        if args.positive_class not in groups:
            sys.exit(f"Error: --positive_class '{args.positive_class}' is not one of the classes: {', '.join(groups)}")
        positive = args.positive_class
        negative = next(g for g in groups if g != positive)
    samples = groups[negative] + groups[positive]
    missing = [s for s in samples if s not in table.columns]
    if missing:
        sys.exit(f"Error: --group_dict names samples that are not columns: {', '.join(missing[:8])}. The table has: {', '.join(table.columns[:15])}")
    if len(set(samples)) < len(samples):
        sys.exit("Error: a sample is named twice in --group_dict.")
    models = words(args.models)
    unknown = [m for m in models if m not in MODELS]
    if unknown:
        sys.exit(f"Error: unknown model '{unknown[0]}'. Choose from: {', '.join(MODELS)}")

    ids = [c for c in args.id_columns.split() if c in table.columns] or [table.columns[0]]
    panel = words(args.features)
    if panel:
        known = set().union(*(set(table[c].astype(str)) for c in ids))
        absent = [f for f in panel if f not in known]
        if absent:
            sys.exit(f"Error: --features names proteins that are not in column(s) {', '.join(ids)}: {', '.join(absent[:8])}")
        table = table[np.logical_or.reduce([table[c].astype(str).isin(panel) for c in ids])]
    values = table[samples].apply(pd.to_numeric, errors="coerce").replace([np.inf, -np.inf], np.nan)
    keep = (values.isna().mean(axis=1) <= args.max_missing_fraction) & (values.nunique(axis=1) > 1)
    table, values = table[keep].reset_index(drop=True), values[keep].reset_index(drop=True)
    if values.empty:
        sys.exit(f"Error: no protein is left after dropping those missing in more than {args.max_missing_fraction:.0%} of samples or constant.")
    x = values.to_numpy(float).T                                    # samples x proteins
    y = np.array([0] * len(groups[negative]) + [1] * len(groups[positive]))
    print(f"Read {len(keep)} proteins, kept {x.shape[1]}; {len(groups[negative])} {negative} (negative) and {len(groups[positive])} {positive} (positive) samples")

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    train = np.arange(len(y))
    held = np.array([], int)
    if args.holdout_fraction > 0:
        try:
            train, held = next(StratifiedShuffleSplit(n_splits=1, test_size=args.holdout_fraction, random_state=args.seed).split(x, y))
        except ValueError as e:
            sys.exit(f"Error: cannot set aside --holdout_fraction {args.holdout_fraction}: {e}")
        train, held = np.sort(train), np.sort(held)
        print(f"Set aside {len(held)} samples as the hold-out test set; cross-validation uses the other {len(train)}")
    smallest = int(np.bincount(y[train]).min())
    if args.cv == "repeated_kfold":
        if not 2 <= args.n_splits <= smallest:
            sys.exit(f"Error: --n_splits {args.n_splits} must be between 2 and the size of the smaller class in the training samples ({smallest}).")
        units = [list(StratifiedKFold(args.n_splits, shuffle=True, random_state=args.seed + r).split(x[train], y[train])) for r in range(args.n_repeats)]
        how = f"{args.n_repeats} x {args.n_splits}-fold stratified cross-validation"
    else:
        try:
            units = [[s] for s in StratifiedShuffleSplit(n_splits=args.n_repeats, test_size=args.test_fraction, random_state=args.seed).split(x[train], y[train])]
        except ValueError as e:
            sys.exit(f"Error: cannot make Monte Carlo splits with --test_fraction {args.test_fraction}: {e}")
        how = f"Monte Carlo cross-validation, {args.n_repeats} random splits with {args.test_fraction:.0%} held out"
    fold_size = min(len(a) for unit in units for a, _ in unit)
    if "knn" in models and args.n_neighbors > fold_size:
        sys.exit(f"Error: --n_neighbors {args.n_neighbors} is more than the {fold_size} samples in a training fold.")
    print(f"{how}; filling of missing values, scaling"
          f"{f' and recursive feature elimination to {args.rfe_features} proteins' if 0 < args.rfe_features < x.shape[1] else ''} are fitted inside each training part")

    per_split, summary, roc_rows, pr_rows, importance_rows, holdout_rows = [], [], [], [], [], []
    predictions = pd.DataFrame({"sample": samples, "class": np.where(y == 1, positive, negative), "set": "cross-validation"})
    predictions.loc[held, "set"] = "hold-out"
    labels_roc, labels_pr = {}, {}
    for model in models:
        rocs, prs, importances, coefficients, kepts = [], [], [], [], []
        score_sum, called, counted = np.zeros(len(y)), np.zeros(len(y)), np.zeros(len(y))
        for number, unit in enumerate(units):
            score, predicted, tested = np.zeros(len(train)), np.zeros(len(train), int), np.zeros(len(train), bool)
            for fold, (fit_rows, test_rows) in enumerate(unit):
                s, p, importance, coefficient, kept = fit_and_score(model, args, args.seed + 1000 * number + fold, x[train][fit_rows], y[train][fit_rows], x[train][test_rows])
                score[test_rows], predicted[test_rows], tested[test_rows] = s, p, True
                importances.append(importance)
                coefficients.append(coefficient)
                kepts.append(kept)
            found = metrics(y[train][tested], score[tested], predicted[tested])
            per_split.append({"model": model, "repeat" if args.cv == "repeated_kfold" else "split": number + 1, "n_tested": int(tested.sum()), **found})
            roc, pr = curves(y[train][tested], score[tested])
            rocs.append(roc)
            prs.append(pr)
            score_sum[train[tested]] += score[tested]
            called[train[tested]] += predicted[tested]
            counted[train[tested]] += 1
        mine = pd.DataFrame([r for r in per_split if r["model"] == model])
        for name in ("accuracy", "sensitivity", "specificity", "balanced_accuracy", "auroc", "average_precision", "kappa"):
            summary.append({"model": model, "metric": name, "mean": mine[name].mean(), "sd": mine[name].std(ddof=1) if len(mine) > 1 else np.nan,
                            "low_2.5%": mine[name].quantile(0.025), "high_97.5%": mine[name].quantile(0.975), "n": len(mine)})
        print(f"  {model}: AUROC {mine['auroc'].mean():.3f}, accuracy {mine['accuracy'].mean():.3f}, sensitivity {mine['sensitivity'].mean():.3f}, "
              f"specificity {mine['specificity'].mean():.3f}, kappa {mine['kappa'].mean():.3f}")
        spread = (lambda a: np.std(a, axis=0, ddof=1)) if len(rocs) > 1 else (lambda a: np.zeros(len(GRID)))
        roc_rows.append(pd.DataFrame({"model": model, "fpr": GRID, "tpr": np.mean(rocs, axis=0), "tpr_sd": spread(rocs)}))
        pr_rows.append(pd.DataFrame({"model": model, "recall": GRID, "precision": np.mean(prs, axis=0), "precision_sd": spread(prs)}))
        sd = f" ± {mine['auroc'].std(ddof=1):.2f}" if len(mine) > 1 else ""
        labels_roc[model] = f"{model} (AUROC {mine['auroc'].mean():.2f}{sd})"
        labels_pr[model] = f"{model} (AP {mine['average_precision'].mean():.2f})"
        with np.errstate(invalid="ignore", divide="ignore"):
            predictions[f"score_{model}"] = score_sum / counted          # mean over the times the sample was in a test part
            predictions[f"called_{positive}_{model}"] = called / counted

        ranked = table[ids].copy()
        ranked.insert(0, "model", model)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")                              # a model without importances is all-NaN, said in the note below
            ranked["importance"] = np.nanmean(importances, axis=0)
            ranked["coefficient"] = np.nanmean(coefficients, axis=0)
        ranked["selection_frequency"] = (np.mean(kepts, axis=0) if 0 < args.rfe_features < x.shape[1]
                                         else np.mean(np.array(importances) > 0, axis=0) if model == "logistic_l1" else np.nan)
        importance_rows.append(ranked.sort_values(["importance", "selection_frequency"], ascending=False, na_position="last"))

        if len(held):
            s, p, *_ = fit_and_score(model, args, args.seed, x[train], y[train], x[held])
            holdout_rows.append({"model": model, "n_train": len(train), "n_test": len(held), **metrics(y[held], s, p)})
            predictions.loc[held, f"score_{model}"] = s
            predictions.loc[held, f"called_{positive}_{model}"] = p
            print(f"    hold-out: AUROC {holdout_rows[-1]['auroc']:.3f}, accuracy {holdout_rows[-1]['accuracy']:.3f}")

    pd.DataFrame(summary).to_csv(out / "cv_metrics.csv", index=False)
    pd.DataFrame(per_split).to_csv(out / "cv_metrics_per_split.csv", index=False)
    roc_table, pr_table = pd.concat(roc_rows), pd.concat(pr_rows)
    roc_table.to_csv(out / "roc_curve.csv", index=False)
    pr_table.to_csv(out / "pr_curve.csv", index=False)
    title = f"{positive} vs {negative}, {how.split(',')[0]}"
    draw(out / "roc_curve.png", roc_table, "fpr", "tpr", labels_roc, ([0, 1], [0, 1]), "1 - specificity", "Sensitivity", title)
    draw(out / "pr_curve.png", pr_table, "recall", "precision", labels_pr, ([0, 1], [y[train].mean()] * 2), "Recall", "Precision", title)
    pd.concat(importance_rows).to_csv(out / "feature_importance.csv", index=False)
    predictions.to_csv(out / "predictions.csv", index=False)
    wrote = ["cv_metrics.csv", "cv_metrics_per_split.csv", "roc_curve.png", "roc_curve.csv", "pr_curve.png", "pr_curve.csv", "feature_importance.csv", "predictions.csv"]
    if holdout_rows:
        pd.DataFrame(holdout_rows).to_csv(out / "holdout_metrics.csv", index=False)
        wrote.append("holdout_metrics.csv")
    silent = [m for m in models if m == "knn" or (m == "svm" and args.svm_kernel != "linear")]
    if silent:
        print(f"No feature importance for {', '.join(silent)}: the model has none of its own")

    if not args.skip_single_marker:
        rng = np.random.default_rng(args.seed)
        marker = pd.DataFrame([single_marker(column, y == 1, rng, args.n_bootstrap, args.n_permutations) for column in x.T])
        marker["adj_p_value"] = np.nan
        tested = marker["p_value"].notna()
        if tested.any():
            marker.loc[tested, "adj_p_value"] = multipletests(marker.loc[tested, "p_value"], method="fdr_bh")[1]
        marker["higher_in"] = np.where(marker["auroc"].isna(), "", np.where(marker["auroc"] >= 0.5, positive, negative))
        marker = pd.concat([table[ids], marker], axis=1).sort_values("auroc", key=lambda a: (a - 0.5).abs(), ascending=False, na_position="last")
        marker.to_csv(out / "single_marker_auc.csv", index=False)
        wrote.append("single_marker_auc.csv")
        print(f"Single-marker AUROC for {int(marker['auroc'].notna().sum())} proteins on all {len(y)} samples "
              f"({args.n_bootstrap} bootstrap resamples, {args.n_permutations} label permutations)")
    print(f"Wrote {', '.join(wrote)}")


if __name__ == "__main__":
    main()
