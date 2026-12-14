from __future__ import annotations

import inspect
import platform
import sys
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


OUT = Path(__file__).resolve().parents[1]


def main() -> None:
    rows = []
    checks = {
        "python": (platform.python_version(), platform.python_version().startswith("3.8.")),
        "scanpy": (sc.__version__, sc.__version__ == "1.8.2"),
        "anndata": (anndata.__version__, anndata.__version__ == "0.7.8"),
        "numpy": (np.__version__, np.__version__ == "1.21.6"),
        "score_genes_signature": (
            str(inspect.signature(sc.tl.score_genes)),
            "ctrl_size: int = 50" in str(inspect.signature(sc.tl.score_genes))
            and "n_bins: int = 25" in str(inspect.signature(sc.tl.score_genes))
            and "random_state" in str(inspect.signature(sc.tl.score_genes)),
        ),
    }
    for check, (observed, passed) in checks.items():
        rows.append({"check": check, "observed": observed, "status": "PASS" if passed else "FAIL"})

    x = sparse.csr_matrix(
        np.asarray(
            [
                [2.0, 0.0, 1.0, 0.0, 3.0, 0.0],
                [1.0, 1.0, 0.0, 1.0, 2.0, 0.0],
                [0.0, 3.0, 1.0, 0.0, 0.0, 2.0],
                [2.0, 2.0, 0.0, 1.0, 0.0, 1.0],
            ],
            dtype=np.float32,
        )
    )
    adata = anndata.AnnData(x, var=pd.DataFrame(index=["ENPP1", "CD3D", "COL1A1", "EPCAM", "VIM", "B2M"]))
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.tl.score_genes(adata, ["ENPP1", "COL1A1"], score_name="preflight_score")
    call_pass = bool(np.isfinite(adata.obs["preflight_score"]).all())
    rows.append(
        {
            "check": "real_function_call_normalize_log1p_score_genes",
            "observed": f"n={adata.n_obs};finite={call_pass}",
            "status": "PASS" if call_pass else "FAIL",
        }
    )
    out = pd.DataFrame(rows)
    (OUT / "provenance").mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT / "provenance" / "environment_preflight.tsv", sep="\t", index=False)
    if not (out["status"] == "PASS").all():
        raise SystemExit("P09 environment preflight failed")
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
