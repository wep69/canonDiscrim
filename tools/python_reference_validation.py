from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
from sklearn.datasets import load_iris
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from scipy.stats import chi2

root = Path(__file__).resolve().parents[1]


def native_reference(X, y):
    X = np.asarray(X, dtype=float)
    y = np.asarray(y)
    levels = np.unique(y)
    n, p = X.shape
    G = len(levels)
    overall = X.mean(axis=0)
    E = np.zeros((p, p))
    H = np.zeros((p, p))
    means = []
    ns = []
    for g in levels:
        Xi = X[y == g]
        m = Xi.mean(axis=0)
        means.append(m)
        ns.append(len(Xi))
        C = Xi - m
        E += C.T @ C
        d = (m - overall)[:, None]
        H += len(Xi) * (d @ d.T)
    means = np.vstack(means)
    dfw = n - G
    Sp = E / dfw
    w, V = np.linalg.eigh(E)
    keep_e = w > 1e-10 * w.max()
    W = V[:, keep_e] @ np.diag(1 / np.sqrt(w[keep_e])) @ V[:, keep_e].T
    M = W @ H @ W
    M = (M + M.T) / 2
    vals, U = np.linalg.eigh(M)
    order = np.argsort(vals)[::-1]
    vals = vals[order]
    U = U[:, order]
    keep = vals > 1e-10 * max(vals.max(), 1.0)
    vals = vals[keep]
    U = U[:, keep]
    A = np.sqrt(dfw) * W @ U
    Z = (X - overall) @ A
    cent = np.vstack([Z[y == g].mean(axis=0) for g in levels])
    rho2 = vals / (1 + vals)
    identity = A.T @ Sp @ A
    return {
        "levels": levels,
        "n": n,
        "p": p,
        "G": G,
        "ns": np.asarray(ns),
        "E": E,
        "H": H,
        "Sp": Sp,
        "values": vals,
        "rho2": rho2,
        "A": A,
        "scores": Z,
        "centroids": cent,
        "identity": identity,
    }


# 1. Independent classical benchmark on iris
D = load_iris()
ref = native_reference(D.data, D.target)
lda = LinearDiscriminantAnalysis(solver="eigen", store_covariance=True).fit(D.data, D.target)
B = lda.scalings_[:, : len(ref["values"])]
Qa = np.linalg.qr(ref["A"])[0]
Qb = np.linalg.qr(B)[0]
s = np.linalg.svd(Qa.T @ Qb, compute_uv=False)
angles = np.arccos(np.clip(s, -1, 1)) * 180 / np.pi
r = np.sqrt(chi2.ppf(0.95, 2) / 50)
Dc = np.linalg.norm(ref["centroids"][:, None, :2] - ref["centroids"][None, :, :2], axis=2)
overlap = Dc <= (2 * r + 1e-12)
np.fill_diagonal(overlap, True)

# 2. Frozen agronomic treatment dataset: verify that the delivered teaching example
# actually contains non-trivial circle-overlap groups.
agro = pd.read_csv(root / "inst/extdata/cda_agro.csv")
group = agro.iloc[:, 0].astype(str).to_numpy()
Xag = agro.iloc[:, 1:].to_numpy(float)
aref = native_reference(Xag, group)
radii = np.sqrt(chi2.ppf(0.95, 2) / aref["ns"])
Dag = np.linalg.norm(
    aref["centroids"][:, None, :2] - aref["centroids"][None, :, :2], axis=2
)
over_ag = Dag <= (radii[:, None] + radii[None, :] + 1e-12)
np.fill_diagonal(over_ag, True)
nontrivial_pairs = int((np.triu(over_ag, 1)).sum())

status = (
    np.max(np.abs(ref["identity"] - np.eye(len(ref["values"])))) < 1e-10
    and np.max(angles) < 1e-6
    and nontrivial_pairs > 0
)

res = {
    "iris_reference": {
        "dataset": "sklearn iris",
        "eigenvalues": ref["values"].tolist(),
        "canonical_squared_correlations": ref["rho2"].tolist(),
        "max_within_standardization_error": float(
            np.max(np.abs(ref["identity"] - np.eye(len(ref["values"]))))
        ),
        "sklearn_max_principal_angle_deg": float(np.max(angles)),
        "chi_square_95_radius_n50_df2": float(r),
        "centroid_distances_first2": Dc.tolist(),
        "circle_overlap_matrix": overlap.astype(int).tolist(),
    },
    "agronomic_confidence_circle_reference": {
        "dataset": "inst/extdata/cda_agro.csv",
        "groups": [str(x) for x in aref["levels"].tolist()],
        "group_sizes": aref["ns"].astype(int).tolist(),
        "chi_square_95_radii_df2": radii.tolist(),
        "centroid_distances_first2": Dag.tolist(),
        "circle_overlap_matrix": over_ag.astype(int).tolist(),
        "nontrivial_direct_overlap_pairs": nontrivial_pairs,
    },
    "status": "PASS" if status else "REVIEW",
}
(root / "inst/metadata/python_reference_validation.json").write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))

if not status:
    sys.exit(1)
