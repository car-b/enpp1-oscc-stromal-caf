#!/usr/bin/env python
"""P02 isolated-runtime preflight for Pertpy 0.10.0 coda models."""

from __future__ import annotations

import importlib.metadata as md
import inspect
import os
import platform
import sys
import time

os.environ.setdefault("JAX_PLATFORM_NAME", "cpu")
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import numpy as np
import pandas as pd
from anndata import AnnData
import pertpy as pt


EXPECTED = {
    "pertpy": "0.10.0",
    "numpyro": "0.21.0",
    "arviz": "0.23.4",
    "ete3": "3.1.3",
    "toytree": "3.0.11",
    "flax": "0.12.8",
    "orbax-checkpoint": "0.11.28",
}


def main() -> None:
    observed = {name: md.version(name) for name in EXPECTED}
    for name, expected in EXPECTED.items():
        if observed[name] != expected:
            raise RuntimeError(f"{name}: expected {expected}, observed {observed[name]}")

    required = {
        "Sccoda.prepare": pt.tl.Sccoda.prepare,
        "Sccoda.run_nuts": pt.tl.Sccoda.run_nuts,
        "Tasccoda.prepare": pt.tl.Tasccoda.prepare,
        "Tasccoda.run_nuts": pt.tl.Tasccoda.run_nuts,
    }
    for label, func in required.items():
        if not callable(func):
            raise RuntimeError(f"Missing callable: {label}")

    counts = pd.DataFrame(
        [[70, 20, 10], [68, 22, 10], [55, 30, 15], [52, 31, 17]],
        index=["R1", "R2", "T1", "T2"],
        columns=["A1", "A2", "B1"],
    )
    obs = pd.DataFrame(
        {"condition": pd.Categorical(["reference", "reference", "target", "target"],
                                     categories=["reference", "target"])},
        index=counts.index,
    )
    formula = "C(condition, Treatment('reference'))"

    sccoda_data = AnnData(X=counts.to_numpy(dtype=float), obs=obs.copy(),
                          var=pd.DataFrame(index=counts.columns))
    sccoda = pt.tl.Sccoda()
    sccoda.prepare(sccoda_data, formula=formula, reference_cell_type="automatic")
    t0 = time.time()
    sccoda.run_nuts(sccoda_data, num_samples=50, num_warmup=50, rng_key=0)
    sccoda_effect = sccoda.get_effect_df(sccoda_data)

    nested_var = pd.DataFrame(
        {"root": ["All_cells"] * 3, "parent_cell_type": ["A", "A", "B"]},
        index=pd.Index(counts.columns, name="nested_state"),
    )
    tascoda_input = AnnData(X=counts.to_numpy(dtype=float), obs=obs.copy(), var=nested_var)
    tascoda = pt.tl.Tasccoda()
    tascoda_data = tascoda.load(
        tascoda_input,
        type="sample_level",
        levels_agg=["root", "parent_cell_type", "nested_state"],
        key_added="lineage",
        add_level_name=True,
    )
    tascoda.prepare(
        tascoda_data,
        formula=formula,
        reference_cell_type="automatic",
        tree_key="lineage",
    )
    tascoda.run_nuts(tascoda_data, num_samples=50, num_warmup=50, rng_key=0)
    tascoda_effect = tascoda.get_effect_df(tascoda_data)
    elapsed = time.time() - t0

    if sccoda_effect.shape[0] != 3 or tascoda_effect.shape[0] != 3:
        raise RuntimeError("Unexpected micro-effect table dimensions")

    print(f"PYTHON_VERSION\t{platform.python_version()}")
    for name, version in observed.items():
        print(f"PACKAGE\t{name}\t{version}\tPASS")
    for label, func in required.items():
        print(f"FUNCTION\t{label}\t{inspect.signature(func)}\tPASS")
    print(f"SCCODA_MICRO\trows={sccoda_effect.shape[0]}\tPASS")
    print(f"TASCCODA_MICRO\trows={tascoda_effect.shape[0]}\tPASS")
    print(f"MICRO_RUNTIME_SECONDS\t{elapsed:.3f}")
    print("P02_PREFLIGHT\tPASS")


if __name__ == "__main__":
    main()
