"""Recalculate the CKM-excluded score and reproduce the revised figures and models."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "results/RMS_Figuras_4_5_objetos_originales.RData"
FUSIONS = ["Fusion_negative", "PAX3-FOXO1", "PAX7-FOXO1", "PAX3-NCOA1"]


def observations(dge_path, signatures_path):
    archive = rdata.read_rda(ARCHIVE)
    counts = rdata.read_rds(dge_path)
    original = archive["score_diferenciacion"]
    ids = list(np.asarray(next(iter(original.coords.values()))))
    frame = archive["modelo_final"]["model"].loc[ids, ["PC1", "CKM", "fusion"]].copy()
    genes = pd.Index(counts["genes"]["gene"])
    samples = counts["samples"]
    columns = samples.index.get_indexer(ids)
    if len(ids) != 64 or len(set(ids)) != 64 or (columns < 0).any():
        raise ValueError("Expected 64 unique tumour identifiers")
    if list(counts["counts"].coords[counts["counts"].dims[1]]) != list(samples.index):
        raise ValueError("Count columns and sample metadata are misaligned")
    signatures = pd.read_excel(signatures_path, sheet_name="Table S4", header=None)
    progenitor, differentiated = [
        signatures.iloc[4:, col].dropna().astype(str).str.strip().tolist()
        for col in (4, 16)
    ]
    if (len(set(progenitor)), len(set(differentiated))) != (171, 215):
        raise ValueError("Unexpected Danielli consensus gene lists")
    progenitor = [g for g in progenitor if g in genes]
    differentiated = [g for g in differentiated if g in genes]
    if (len(progenitor), len(differentiated)) != (168, 208) or "CKM" not in differentiated or "CKM" in progenitor:
        raise ValueError("Unexpected signature membership")
    for gene in set(progenitor + differentiated):
        if sum(genes == gene) != 1:
            raise ValueError(f"Ambiguous expression row for {gene}")

    # edgeR log-CPM with prior.count = 2, using effective library sizes
    effective = (samples["lib.size"] * samples["norm.factors"]).to_numpy()
    prior = 2 * effective / effective.mean()
    logcpm = np.log2((counts["counts"].values[:, columns] + prior[columns])
                     / (effective[columns] + 2 * prior[columns]) * 1e6)
    np.testing.assert_allclose(logcpm[genes.get_loc("CKM")], frame.CKM, atol=1e-12, rtol=0)
    z = pd.DataFrame(stats.zscore(logcpm, axis=1, ddof=1), index=genes)
    baseline = z.loc[progenitor].mean().to_numpy()
    np.testing.assert_allclose(z.loc[differentiated].mean().to_numpy() - baseline,
                               original.values, atol=1e-12, rtol=0)
    differentiated.remove("CKM")
    frame["score_without_CKM"] = z.loc[differentiated].mean().to_numpy() - baseline
    frame.index.name = "sample"
    return frame


def fit(frame, use_score=True, robust=False):
    categories = [c for c in FUSIONS[1:] if c in frame.fusion.values]
    predictors = {"Intercept": np.ones(len(frame)), "CKM": frame.CKM}
    if use_score:
        predictors["score_without_CKM"] = frame.score_without_CKM
    predictors.update({c: (frame.fusion == c).astype(float) for c in categories})
    x = np.column_stack(list(predictors.values()))
    y = frame.PC1.to_numpy()
    beta, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    if rank != x.shape[1]:
        raise ValueError("Regression design is rank deficient")
    residual = y - x @ beta
    inverse = np.linalg.inv(x.T @ x)
    df = len(y) - rank
    rss = residual @ residual
    covariance = inverse * (rss / df)
    if robust:
        leverage = np.einsum("ij,ij->i", x @ inverse, x)
        if np.any(np.isclose(leverage, 1)):
            raise ValueError("HC3 requires leverage below 1")
        adjusted = x * (residual / (1 - leverage))[:, None]
        covariance = inverse @ (adjusted.T @ adjusted) @ inverse
    se = np.sqrt(np.diag(covariance))
    half_width = stats.t.ppf(.975, df) * se
    return pd.DataFrame({
        "term": list(predictors), "n": len(y), "beta": beta, "se": se,
        "ci_low": beta - half_width, "ci_high": beta + half_width,
        "p": 2 * stats.t.sf(np.abs(beta / se), df),
        "r_squared": 1 - rss / ((y - y.mean()) ** 2).sum(),
        "inference": "HC3" if robust else "conventional",
    })


def figures(frame, main_fit, output):
    plt.rcParams.update({"font.size": 11, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(7.4, 6.1), layout="constrained")
    grid = fig.add_gridspec(2, 4)
    axes = [fig.add_subplot(grid[0, :2]), fig.add_subplot(grid[0, 2:]),
            fig.add_subplot(grid[1, 1:3])]
    labels = {"CKM": "CKM expression (log₂ CPM)", "PC1": "Metabolic PC1",
              "score_without_CKM": "Differentiation-related score"}
    pairs = [("CKM", "PC1"), ("CKM", "score_without_CKM"),
             ("score_without_CKM", "PC1")]
    rows = []
    for panel, ax, (x, y) in zip("ABC", axes, pairs):
        rho, p = stats.spearmanr(frame[x], frame[y])
        rows.append({"panel": panel, "x": x, "y": y, "rho": rho, "p": p})
        ax.scatter(frame[x], frame[y], s=20, color="#245278", alpha=.8, edgecolors="none")
        ax.set(xlabel=labels[x], ylabel=labels[y])
        ax.margins(x=.08, y=.10)
        p_label = f"{p:.6f}" if panel == "A" else f"{p:.3f}"
        if panel == "B":
            mantissa, exponent = f"{p:.2e}".split("e")
            p_label = rf"{mantissa}\times10^{{{int(exponent)}}}"
        ax.set_title(rf"$\rho = {rho:.3f},\ p = {p_label}$", fontsize=10, pad=7)
        ax.set_title(panel, loc="left", fontweight="bold", pad=7)
    fig.savefig(output / "Figure_4_CKM_excluded.pdf", bbox_inches="tight")
    plt.close(fig)
    pd.DataFrame(rows).to_csv(output / "figure_4_correlations.csv", index=False)

    fig, ax = plt.subplots(figsize=(7.4, 3.5), layout="constrained")
    shown = main_fit.iloc[1:]
    positions = np.arange(len(shown))
    ax.axvline(0, color=".55", ls="--", lw=1)
    ax.errorbar(shown.beta, positions,
                xerr=[shown.beta - shown.ci_low, shown.ci_high - shown.beta],
                fmt="o", color="#245278", capsize=4)
    ax.set_yticks(positions, ["CKM expression", labels["score_without_CKM"]] +
                  [c.replace("-", "–") + " vs fusion-negative" for c in FUSIONS[1:]])
    ax.invert_yaxis()
    ax.set_xlabel("Regression coefficient (95% CI)")
    ax.tick_params(axis="y", length=0)
    fig.savefig(output / "Figure_5_CKM_excluded.pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dge", type=Path)
    parser.add_argument("signatures", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    frame = observations(args.dge, args.signatures)
    frame.to_csv(args.output / "ckm_revision_observations.csv")
    influential = ["RMS209.1", "RMS2040"]
    subset = frame[frame.fusion.isin(FUSIONS[:2])]
    without_singleton = frame[frame.fusion != "PAX3-NCOA1"]
    main_fit = fit(frame)
    models = [
        ("fusion_adjusted_57", fit(subset, use_score=False)),
        ("fusion_adjusted_55", fit(subset.drop(index=influential), use_score=False)),
        ("fusion_adjusted_55_HC3", fit(subset.drop(index=influential), use_score=False, robust=True)),
        ("full_64", main_fit),
        ("full_sensitivity_63_HC3", fit(without_singleton, robust=True)),
        ("full_sensitivity_61_HC3", fit(without_singleton.drop(index=influential), robust=True)),
    ]
    all_models = pd.concat([model.assign(model=name) for name, model in models])
    all_models.to_csv(args.output / "ckm_revision_models.csv", index=False)
    figures(frame, main_fit, args.output)


if __name__ == "__main__":
    main()
