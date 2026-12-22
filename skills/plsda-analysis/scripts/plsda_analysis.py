#!/usr/bin/env python3
"""PLS-DA (and PCA followed by linear discriminant analysis) of samples on a group mapping.

PLS-DA: PLS regression (scikit-learn PLSRegression, NIPALS, regression mode) of the scaled protein
matrix on the dummy matrix of the classes, one 0/1 column per group (Barker & Rayens 2003,
J Chemometrics 17:166). A sample is assigned to the class with the largest predicted value.

VIP (Wold, Sjostrom & Eriksson 2001, Chemom Intell Lab Syst 58:109):
    VIP_j = sqrt( p * sum_a SSY_a (w_ja / |w_a|)^2 / sum_a SSY_a ),  SSY_a = |q_a|^2 t_a't_a
so the mean of VIP^2 over the p proteins is 1.

Q2 = 1 - PRESS / TSS over the held-out samples of a stratified k-fold cross-validation, the
scaling and the class means being taken from the training samples of each fold. The permutation
test (Westerhuis et al. 2008, Metabolomics 4:81) shuffles the class labels and repeats the whole
cross-validation; p = (1 + number of shuffles at least as good) / (1 + number of shuffles).

Sparse variant: for each component the weight vector (first left singular vector of X'Y) keeps
only its N largest entries in absolute value; the others are set to zero before the scores are
computed. mixOmics sPLS-DA (Le Cao et al. 2011, BMC Bioinformatics 12:253) instead soft-thresholds
the vector (a lasso penalty), which also shrinks the kept weights.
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
from scipy import stats

COLOURS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def scaler(X, how):
    """Mean and divisor per protein, from the samples given."""
    sd = X.std(axis=0, ddof=1)
    sd[sd < 1e-12] = 1.0
    return X.mean(axis=0), {"center": np.ones_like(sd), "unit": sd, "pareto": np.sqrt(sd)}[how]


def fit_pls(X, Y, n_components, keep):
    """Weights W, X loadings P, Y loadings Q and scores T of a PLS of centred X on centred Y.
    keep > 0 leaves only the `keep` largest weights of each component (the sparse variant)."""
    if not keep:
        from sklearn.cross_decomposition import PLSRegression
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            model = PLSRegression(n_components=n_components, scale=False, max_iter=1000, tol=1e-10).fit(X, Y)
        return model.x_weights_, model.x_loadings_, model.y_loadings_, model.x_scores_
    X, Y = X.copy(), Y.copy()
    W, P, Q, T = [], [], [], []
    for _ in range(n_components):
        w = np.linalg.svd(X.T @ Y, full_matrices=False)[0][:, 0]
        w[np.argsort(np.abs(w))[:max(0, len(w) - keep)]] = 0.0
        w = w / np.linalg.norm(w) * np.sign(w[np.argmax(np.abs(w))])
        t = X @ w
        p, q = X.T @ t / (t @ t), Y.T @ t / (t @ t)
        X, Y = X - np.outer(t, p), Y - np.outer(t, q)
        W, P, Q, T = W + [w], P + [p], Q + [q], T + [t]
    return tuple(np.column_stack(m) for m in (W, P, Q, T))


def predict(model, X):
    """Predicted (centred) Y of new samples for 1, 2, ... components, and their scores."""
    W, P, Q, _ = model
    X, fitted, steps, scores = X.copy(), 0.0, [], []
    for a in range(W.shape[1]):
        t = X @ W[:, a]
        X = X - np.outer(t, P[:, a])
        fitted = fitted + np.outer(t, Q[:, a])
        steps.append(fitted)
        scores.append(t)
    return steps, np.column_stack(scores)


def vip(model):
    W, _, Q, T = model
    explained = (Q ** 2).sum(axis=0) * (T ** 2).sum(axis=0)
    return np.sqrt(W.shape[0] * ((W / np.linalg.norm(W, axis=0)) ** 2 @ explained) / explained.sum())


def cross_validate(X, classes, n_classes, method, scaling, n_components, keep, folds, seed):
    """Q2 for 1..n_components (PLS-DA only) and the class predicted for each sample when held out."""
    from sklearn.model_selection import StratifiedKFold
    Y = np.eye(n_classes)[classes]
    press, total, predicted = np.zeros(n_components), 0.0, np.zeros(len(classes), dtype=int)
    for train, test in StratifiedKFold(folds, shuffle=True, random_state=seed).split(X, classes):
        mean, divisor = scaler(X[train], scaling)
        A, B = (X[train] - mean) / divisor, (X[test] - mean) / divisor
        if method == "pca_lda":
            predicted[test] = pca_lda(A, classes[train], n_components)[1](B)
            continue
        centre = Y[train].mean(axis=0)
        steps, _ = predict(fit_pls(A, Y[train] - centre, n_components, keep), B)
        press += [((Y[test] - centre - fitted) ** 2).sum() for fitted in steps]
        total += ((Y[test] - centre) ** 2).sum()
        predicted[test] = np.argmax(steps[-1] + centre, axis=1)
    return (1 - press / total if method == "plsda" else None), predicted


def pca_lda(X, classes, n_components):
    """Linear discriminant analysis on the first principal components: (transform, predict)."""
    from sklearn.decomposition import PCA
    from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
    pca = PCA(n_components=n_components, svd_solver="full").fit(X)
    lda = LinearDiscriminantAnalysis().fit(pca.transform(X), classes)
    return (lambda Z: lda.transform(pca.transform(Z))), (lambda Z: lda.predict(pca.transform(Z)))


def ellipse(points, level):
    radius = np.sqrt(2 * stats.f.ppf(level, 2, len(points) - 1))
    values, vectors = np.linalg.eigh(np.cov(points.T))
    angle = np.linspace(0, 2 * np.pi, 200)
    return points.mean(axis=0) + (np.column_stack([np.cos(angle), np.sin(angle)]) * np.sqrt(np.clip(values, 0, None)) * radius) @ vectors.T


def main():
    parser = argparse.ArgumentParser(description="PLS-DA or PCA-LDA of samples, with cross-validation and a permutation test")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--group_dict", required=True, help='JSON {"control": ["s1","s2"], "treated": ["s3","s4"]}')
    parser.add_argument("--method", default="plsda", choices=["plsda", "pca_lda"])
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns, space-separated")
    parser.add_argument("--n_components", type=int, default=2, help="Latent variables (plsda) or principal components fed to the LDA (pca_lda)")
    parser.add_argument("--scaling", default="unit", choices=["unit", "pareto", "center"])
    parser.add_argument("--missing", default="complete", choices=["complete", "row_mean"])
    parser.add_argument("--sparse_top_n", type=int, default=0, help="Keep only this many proteins per component (0 = all)")
    parser.add_argument("--cv_folds", type=int, default=7, help="Capped at the size of the smallest group")
    parser.add_argument("--n_permutations", type=int, default=100, help="0 = no permutation test")
    parser.add_argument("--top_vip", type=int, default=20, help="Proteins shown in the VIP plot")
    parser.add_argument("--ellipses", action="store_true", help="Confidence ellipse per group of three or more samples")
    parser.add_argument("--ellipse_level", type=float, default=0.95)
    parser.add_argument("--label_points", action="store_true", help="Write each sample's name beside its point")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    table = read_table(args.input)
    ids = [c for c in args.id_columns.replace(",", " ").split() if c in table.columns]
    try:
        groups = json.loads(args.group_dict)
    except ValueError as error:
        sys.exit(f"Error: --group_dict is not JSON ({error}). Write it as {{\"control\": [\"s1\", \"s2\"], \"treated\": [\"s3\", \"s4\"]}}")
    samples = [s for members in groups.values() for s in members]
    absent = [s for s in samples if s not in table.columns]
    if absent:
        sys.exit(f"Error: --group_dict names columns the table does not have: {', '.join(absent)}. Its columns: {', '.join(map(str, table.columns[:20]))}")
    if len(set(samples)) < len(samples):
        sys.exit("Error: a sample is named in more than one group of --group_dict; each sample belongs to one class.")
    names = list(groups)
    smallest = min(len(groups[g]) for g in names)
    if len(names) < 2 or smallest < 2:
        sys.exit(f"Error: a discriminant analysis needs two or more groups of at least 2 samples; got {', '.join(f'{g}: {len(groups[g])}' for g in names)}.")
    classes = np.array([i for i, g in enumerate(names) for _ in groups[g]])

    values = table[samples].apply(pd.to_numeric, errors="coerce").replace([np.inf, -np.inf], np.nan)
    holes = values.isna().any(axis=1)
    if args.missing == "complete":
        keep_rows = ~holes
        print(f"Missing values: kept the {int(keep_rows.sum())} proteins with a value in every sample, dropped {int(holes.sum())}")
    else:
        keep_rows = values.notna().any(axis=1)
        values = values.apply(lambda row: row.fillna(row.mean()), axis=1)
        print(f"Missing values: filled {int(holes[keep_rows].sum())} proteins with their own mean; dropped {int((~keep_rows).sum())} empty rows")
    values = values[keep_rows]
    varies = values.std(axis=1, ddof=1) > 1e-12
    values = values[varies]
    features = table.loc[values.index, ids].reset_index(drop=True) if ids else pd.DataFrame({"row": values.index + 1})
    X = values.to_numpy(float).T
    n, p = X.shape
    if p < 2:
        sys.exit(f"Error: {p} protein(s) left after handling missing values; use --missing row_mean, or impute the table first.")
    print(f"Read {Path(args.input).name}: {n} samples in {len(names)} groups ({', '.join(f'{g}: {len(groups[g])}' for g in names)}), {p} proteins")

    folds = max(2, min(args.cv_folds, smallest))
    room = n - int(np.ceil(n / folds)) - 1 - (len(names) if args.method == "pca_lda" else 0)
    n_components = max(1, min(args.n_components, room, p))
    if n_components < args.n_components:
        print(f"Components cut from {args.n_components} to {n_components}: the training part of each fold has too few samples for more")
    keep = args.sparse_top_n if args.method == "plsda" else 0
    lv = [f"LV{a + 1}" for a in range(n_components)]

    mean, divisor = scaler(X, args.scaling)
    Z = (X - mean) / divisor
    Y = np.eye(len(names))[classes]
    Y = Y - Y.mean(axis=0)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    summary = {"method": args.method, "samples": n, "proteins": p, "components": n_components, "scaling": args.scaling, "cv_folds": folds}

    if args.method == "plsda":
        model = fit_pls(Z, Y, n_components, keep)
        W, P, Q, T = model
        scores, columns = T, lv
        r2x = [1 - ((Z - T[:, :a] @ P[:, :a].T) ** 2).sum() / (Z ** 2).sum() for a in range(1, n_components + 1)]
        r2y = [1 - ((Y - T[:, :a] @ Q[:, :a].T) ** 2).sum() / (Y ** 2).sum() for a in range(1, n_components + 1)]
        importance = features.copy()
        importance["VIP"] = vip(model)
        for a, name in enumerate(lv):
            importance[f"weight_{name}"] = W[:, a]
        if keep:
            importance["selected"] = (W != 0).any(axis=1)
            summary["sparse_top_n"] = keep
        importance = importance.sort_values("VIP", ascending=False)
        importance.to_csv(out / "plsda_vip.csv", index=False)
    else:
        transform, _ = pca_lda(Z, classes, n_components)
        scores = transform(Z)
        columns = [f"LD{a + 1}" for a in range(scores.shape[1])]

    from sklearn.metrics import accuracy_score, balanced_accuracy_score
    q2, predicted = cross_validate(X, classes, len(names), args.method, args.scaling, n_components, keep, folds, args.seed)
    accuracy, balanced = accuracy_score(classes, predicted), balanced_accuracy_score(classes, predicted)
    if args.method == "plsda":
        performance = pd.DataFrame({"components": range(1, n_components + 1), "R2X": r2x, "R2Y": r2y, "Q2": q2})
        performance.to_csv(out / "plsda_performance.csv", index=False)
        summary.update(R2X=r2x[-1], R2Y=r2y[-1], Q2=q2[-1])
        print(f"{n_components} components: R2X {r2x[-1]:.3f}, R2Y {r2y[-1]:.3f}, Q2 {q2[-1]:.3f} ({folds}-fold)")
    summary.update(cv_accuracy=accuracy, cv_balanced_accuracy=balanced)
    print(f"Cross-validated accuracy {accuracy:.3f} (balanced {balanced:.3f}), {folds} folds")

    frame = pd.DataFrame(scores, columns=columns)
    frame.insert(0, "sample", samples)
    frame.insert(1, "group", [names[c] for c in classes])
    frame["predicted_group_cv"] = [names[c] for c in predicted]
    prefix = args.method
    frame.to_csv(out / f"{prefix}_scores.csv", index=False)

    if args.n_permutations > 0:
        rng = np.random.default_rng(args.seed)
        rows = []
        for i in range(args.n_permutations):
            shuffled = rng.permutation(classes)
            q2_i, predicted_i = cross_validate(X, shuffled, len(names), args.method, args.scaling, n_components, keep, folds, args.seed)
            rows.append({"permutation": i + 1, "Q2": q2_i[-1] if q2_i is not None else np.nan, "cv_accuracy": accuracy_score(shuffled, predicted_i)})
        permuted = pd.DataFrame(rows)
        permuted.to_csv(out / f"{prefix}_permutations.csv", index=False)
        summary["permutations"] = args.n_permutations
        summary["permutation_p_accuracy"] = (1 + (permuted["cv_accuracy"] >= accuracy - 1e-12).sum()) / (1 + args.n_permutations)
        if args.method == "plsda":
            summary["permutation_p_Q2"] = (1 + (permuted["Q2"] >= q2[-1] - 1e-12).sum()) / (1 + args.n_permutations)
        print(f"Permutation test, {args.n_permutations} shuffles of the labels: " +
              ", ".join(f"p ({k[14:]}) = {v:.4f}" for k, v in summary.items() if k.startswith("permutation_p")))
        measure = "Q2" if args.method == "plsda" else "cv_accuracy"
        fig, ax = plt.subplots(figsize=(5, 3.6))
        ax.hist(permuted[measure], bins=20, color="#b6d5f8", edgecolor="white")
        ax.axvline(q2[-1] if args.method == "plsda" else accuracy, color=COLOURS[1], linewidth=2, label="observed")
        ax.set_xlabel(f"{measure} with shuffled labels")
        ax.set_ylabel("permutations")
        ax.legend(frameon=False)
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        fig.savefig(out / f"{prefix}_permutations.png", dpi=200)
        plt.close(fig)
    pd.DataFrame({"metric": list(summary), "value": list(summary.values())}).to_csv(out / f"{prefix}_summary.csv", index=False)

    fig, ax = plt.subplots(figsize=(6.4, 5))
    flat = scores.shape[1] == 1          # one axis only: one row of points per group
    for i, g in enumerate(names):
        at = classes == i
        x, y = scores[at, 0], np.full(at.sum(), float(i)) if flat else scores[at, 1]
        ax.scatter(x, y, s=46, color=COLOURS[i % 8], edgecolor="white", linewidth=0.6, label=g, zorder=3)
        if args.ellipses and not flat and at.sum() >= 3:
            line = ellipse(scores[at][:, :2], args.ellipse_level)
            ax.plot(line[:, 0], line[:, 1], color=COLOURS[i % 8], linewidth=1.2)
        if args.label_points:
            for text, px, py in zip(np.array(samples)[at], x, y):
                ax.annotate(text, (px, py), xytext=(4, 4), textcoords="offset points", fontsize=7, color="#333333")
    ax.axvline(0, color="#e7e7e7", linewidth=0.8, zorder=1)
    if args.method == "plsda":
        step = np.diff([0] + r2x)
        ax.set_xlabel(f"{columns[0]} ({100 * step[0]:.1f}% of X)")
    else:
        ax.set_xlabel(columns[0])
    if flat:
        ax.set_yticks(range(len(names)), names)
        ax.set_ylim(-0.6, len(names) - 0.4)
    else:
        ax.axhline(0, color="#e7e7e7", linewidth=0.8, zorder=1)
        ax.set_ylabel(f"{columns[1]} ({100 * step[1]:.1f}% of X)" if args.method == "plsda" else columns[1])
        ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5))
    ax.set_title(args.title or {"plsda": "sPLS-DA scores" if keep else "PLS-DA scores", "pca_lda": "PCA-LDA scores"}[args.method])
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / f"{prefix}_scores.png", dpi=200)
    plt.close(fig)

    if args.method == "plsda":
        shown = importance.head(args.top_vip).iloc[::-1]
        fig, ax = plt.subplots(figsize=(5, 1.2 + 0.24 * len(shown)))
        ax.barh(shown[features.columns[0]].astype(str).str.slice(0, 28), shown["VIP"], color=COLOURS[0], height=0.6)
        ax.axvline(1, color="#555555", linewidth=0.8, linestyle="--")
        ax.set_xlabel("VIP")
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        fig.savefig(out / "plsda_vip.png", dpi=200)
        plt.close(fig)
        print(f"{int((importance['VIP'] > 1).sum())} proteins with VIP > 1" + (f"; {int(importance['selected'].sum())} selected by the sparse model" if keep else ""))
    print(f"Wrote to {out.name}: " + ", ".join(sorted(f.name for f in out.glob(f"{prefix}_*"))))


if __name__ == "__main__":
    main()
