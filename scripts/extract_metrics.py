#!/usr/bin/env python3
"""Pull the notebook's reported metrics into a machine-readable report.

The analysis lives in `notebook.ipynb` and its outputs are committed, so the
numbers already exist; they are just trapped in printed tables. This reads the
*executed* notebook and writes `reports/metrics.json`, so anything quoting this
work (README, a portfolio page) can cite a file instead of a screenshot.

It re-runs nothing and needs no data: if the notebook is re-executed, re-run this
afterwards and the report follows. If an expected block is missing it fails
loudly rather than emitting a partial report.

    python3 scripts/extract_metrics.py
"""

from __future__ import annotations

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NB = ROOT / "notebook.ipynb"
OUT = ROOT / "reports" / "metrics.json"

FLOAT = re.compile(r"-?\d+\.\d+|\bNaN\b")
METRICS = ["recall", "assignment_accuracy", "auroc", "precision", "f1", "n_markers"]
COLUMNS = ["tau_expr_ge_1", "tau_expr_ge_2", "baseline_rank_genes"]


def outputs(nb):
    for cell in nb["cells"]:
        if cell.get("cell_type") != "code":
            continue
        for o in cell.get("outputs", []):
            text = "".join(o.get("text", []))
            if not text and "data" in o:
                text = "".join(o["data"].get("text/plain", []))
            if text.strip():
                yield text


def num(tok):
    return None if tok == "NaN" else float(tok)


def comparison_table(blocks):
    """The three-way comparison, printed by pandas across two wrapped blocks."""
    block = next((b for b in blocks if "specificity expr>=1.0" in b), None)
    if block is None:
        raise SystemExit("comparison table not found in notebook outputs")
    table = {}
    for metric in METRICS:
        vals = []
        for line in block.splitlines():
            if line.split(" ")[0] == metric:
                vals += [num(t) for t in FLOAT.findall(line)]
        if len(vals) != len(COLUMNS):
            raise SystemExit(f"{metric}: expected {len(COLUMNS)} values, got {vals}")
        table[metric] = dict(zip(COLUMNS, vals))
    return table


def scalar(blocks, pattern, cast=float):
    for b in blocks:
        m = re.search(pattern, b)
        if m:
            return tuple(cast(g) for g in m.groups()) if len(m.groups()) > 1 \
                else cast(m.group(1))
    raise SystemExit(f"pattern not found: {pattern}")


def main() -> None:
    nb = json.loads(NB.read_text())
    blocks = list(outputs(nb))

    sig_markers = scalar(blocks, r"per-group-specific genes significant \(q<0\.05\):\s*(\d+)/(\d+)", int)
    sig_noise = scalar(blocks, r"high-tau noise genes significant \(q<0\.05\):\s*(\d+)/(\d+)", int)

    jaccard = {}
    for b in blocks:
        for pct, val in re.findall(r"downsample (\d+)%: Jaccard vs full top-specific set = ([\d.]+)", b):
            jaccard[f"downsample_{pct}pct"] = float(val)
    if not jaccard:
        raise SystemExit("downsample Jaccard lines not found")

    markers = []
    for b in blocks:
        for tissue, gene, tau in re.findall(
                r"^\s+(\w+)\s+([A-Za-z0-9_.-]+)\s+tau=([\d.]+) ->", b, re.M):
            markers.append(dict(tissue=tissue, gene=gene, tau=float(tau)))

    cells, genes = scalar(blocks, r"n_obs × n_vars = (\d+) × (\d+)", int)

    report = dict(
        dataset=dict(cells=cells, genes=genes),
        comparison=comparison_table(blocks),
        significance=dict(
            per_group_markers=dict(significant=sig_markers[0], n=sig_markers[1]),
            high_tau_noise=dict(significant=sig_noise[0], n=sig_noise[1]),
        ),
        stability_jaccard=jaccard,
        cross_tissue_markers_recovered=markers,
        note=("extracted from the executed notebook.ipynb; re-run this script "
              "after re-executing the notebook"),
    )

    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)}")
    c = report["comparison"]
    for m in ("recall", "assignment_accuracy", "auroc"):
        print(f"  {m:<20} " + "  ".join(
            f"{k}={c[m][k]}" for k in COLUMNS))
    print(f"  significant markers  {sig_markers[0]}/{sig_markers[1]}"
          f"   noise {sig_noise[0]}/{sig_noise[1]}")
    print(f"  organ markers recovered: {len(markers)}")


if __name__ == "__main__":
    main()
