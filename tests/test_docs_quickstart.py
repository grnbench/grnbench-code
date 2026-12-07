"""Smoke tests for the documented README quickstart workflows.

Verifies that copy-pasting the quickstart commands with public/synthetic sample
assets works from a clean directory using the currently installed environment.
The separate wheel-install tests cover non-editable installation.
"""

import json
import subprocess
import sys
from pathlib import Path


def test_readme_quickstart_demo_and_one_command_run(tmp_path):
    """Test the documented self-contained demo and one-command run."""
    demo_dir = tmp_path / "demo_data"
    run_dir = tmp_path / "runs" / "mydata"

    # Step 1: grnbench demo --out demo_data
    cmd_demo = [sys.executable, "-m", "grnbench", "demo", "--out", str(demo_dir)]
    res_demo = subprocess.run(cmd_demo, cwd=tmp_path, capture_output=True, text=True)
    assert res_demo.returncode == 0, f"grnbench demo failed:\n{res_demo.stderr}"
    assert (demo_dir / "counts.h5ad").exists()
    assert (demo_dir / "tfs.txt").exists()
    assert (demo_dir / "gold.tsv").exists()

    # Step 2: grnbench run --data ... --out ... --tf-list ... --gold ...
    cmd_run = [
        sys.executable,
        "-m",
        "grnbench",
        "run",
        "--data",
        str(demo_dir / "counts.h5ad"),
        "--out",
        str(run_dir),
        "--tf-list",
        str(demo_dir / "tfs.txt"),
        "--gold",
        str(demo_dir / "gold.tsv"),
        "--methods",
        "spearman_signed",
        "--skip-nulls",
    ]
    res_run = subprocess.run(cmd_run, cwd=tmp_path, capture_output=True, text=True)
    assert res_run.returncode == 0, f"grnbench run failed:\n{res_run.stderr}"
    assert (run_dir / "prep" / "processed.h5ad").exists()
    assert (run_dir / "infer" / "spearman_signed.edges.tsv.gz").exists()
    assert (run_dir / "eval" / "eval_report.json").exists()
    assert (run_dir / "eval" / "eval_report.html").exists()
    assert (run_dir / "run_manifest.json").exists()

    manifest = json.loads((run_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest.get("status") == "ok"


def test_readme_quickstart_stage_by_stage(tmp_path):
    """Test the documented stage-by-stage CLI commands."""
    demo_dir = tmp_path / "demo_data"
    prep_dir = tmp_path / "runs" / "stage_prep"
    infer_dir = tmp_path / "runs" / "stage_infer"
    eval_dir = tmp_path / "runs" / "stage_eval"

    # Seed demo assets
    subprocess.run([sys.executable, "-m", "grnbench", "demo", "--out", str(demo_dir)], cwd=tmp_path, check=True)

    # 1. grnbench prep
    cmd_prep = [
        sys.executable,
        "-m",
        "grnbench",
        "prep",
        str(demo_dir / "counts.h5ad"),
        "--out",
        str(prep_dir),
        "--tf-list",
        str(demo_dir / "tfs.txt"),
    ]
    res_prep = subprocess.run(cmd_prep, cwd=tmp_path, capture_output=True, text=True)
    assert res_prep.returncode == 0, f"grnbench prep failed:\n{res_prep.stderr}"
    assert (prep_dir / "processed.h5ad").exists()

    # 2. grnbench infer
    cmd_infer = [
        sys.executable,
        "-m",
        "grnbench",
        "infer",
        str(prep_dir / "processed.h5ad"),
        "--out",
        str(infer_dir),
        "--tf-list",
        str(demo_dir / "tfs.txt"),
        "--methods",
        "spearman_signed",
    ]
    res_infer = subprocess.run(cmd_infer, cwd=tmp_path, capture_output=True, text=True)
    assert res_infer.returncode == 0, f"grnbench infer failed:\n{res_infer.stderr}"
    assert (infer_dir / "spearman_signed.edges.tsv.gz").exists()

    # 3. grnbench eval
    cmd_eval = [
        sys.executable,
        "-m",
        "grnbench",
        "eval",
        str(infer_dir / "spearman_signed.edges.tsv.gz"),
        "--gold",
        str(demo_dir / "gold.tsv"),
        "--out",
        str(eval_dir),
    ]
    res_eval = subprocess.run(cmd_eval, cwd=tmp_path, capture_output=True, text=True)
    assert res_eval.returncode == 0, f"grnbench eval failed:\n{res_eval.stderr}"
    assert (eval_dir / "eval_report.json").exists()
    assert (eval_dir / "eval_report.html").exists()
