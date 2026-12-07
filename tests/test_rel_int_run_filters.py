"""`grnbench run` accepts the same cell filters as `prep` and hands them to it (the README says so)."""
import json
import subprocess
import sys


def test_run_applies_the_mitochondrial_cap_like_prep(tmp_path):
    def grnbench(*args):
        done = subprocess.run([sys.executable, "-m", "grnbench", *args], cwd=tmp_path, capture_output=True, text=True)
        assert done.returncode == 0, done.stderr + done.stdout

    grnbench("demo", "--out", "demo")
    grnbench("run", "--data", "demo/counts.h5ad", "--out", "r", "--tf-list", "demo/tfs.txt",
             "--methods", "spearman_signed", "--skip-nulls", "--max-pct-mito", "20", "--min-genes-per-cell", "200")
    grnbench("prep", "demo/counts.h5ad", "--out", "p", "--tf-list", "demo/tfs.txt",
             "--max-pct-mito", "20", "--min-genes-per-cell", "200")
    kept = [json.loads((tmp_path / d / "manifest.json").read_text())["thresholds"]["max_pct_mito_cell"]
            for d in ("r/prep", "p")]
    assert kept == [20.0, 20.0]
    from anndata import read_h5ad
    assert read_h5ad(tmp_path / "r/prep/processed.h5ad").shape == read_h5ad(tmp_path / "p/processed.h5ad").shape
