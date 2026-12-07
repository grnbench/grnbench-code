"""Tests for grnbench.paper_checker: deterministic validation of manuscript against paper/CLAIMS.md."""
from pathlib import Path
import pytest

from conftest import requires_paths
from grnbench.manuscript import SECTION_FILES, assemble_manuscript, main as manuscript_main
from grnbench.paper_checker import (
    ClaimRecord,
    Finding,
    Severity,
    check_claims_ledger_integrity,
    check_manuscript_claim_mappings,
    check_submission_eligibility,
    check_experiment_ids,
    check_generated_number_provenance,
    check_claim_result_files,
    check_source_note_paths,
    parse_claims_ledger,
    run_paper_audit,
)


# These read the unpublished manuscript sources, which a publication export leaves out.
needs_manuscript = requires_paths("paper/CLAIMS.md", "paper/manuscript/sections/00_front_abstract.md",
                                  "experiments/README.md")


@pytest.fixture
def sample_claims():
    return {
        "C1": ClaimRecord(
            claim_id="C1",
            text="Exploratory motif prior lift",
            experiments=["EXP-20260925-LM-1"],
            result_files="paper/tables/T_models_real_EXP-20260925-LM-1.md",
            status="draft",
            reproduced_by="-",
        ),
        "C4": ClaimRecord(
            claim_id="C4",
            text="Confirmatory Pearson lift",
            experiments=["EXP-20260925-LM-2"],
            result_files="paper/tables/T_motif_lift_real.md",
            status="reproduced-computational",
            reproduced_by="agent rerun",
        ),
        "C5": ClaimRecord(
            claim_id="C5",
            text="Confirmatory RegDiffusion and GRNBoost2 lift",
            experiments=["EXP-20260926-LM-1"],
            result_files="paper/tables/T_motif_lift_real.md",
            status="reproduced",
            reproduced_by="second person (GB)",
        ),
        "C6": ClaimRecord(
            claim_id="C6",
            text="Replicates C4 and C5 on 20 disjoint datasets",
            experiments=["EXP-20261002-LM-1"],
            result_files="paper/tables/T_motif_lift_real.md",
            status="reproduced",
            reproduced_by="second person (GB)",
        ),
        "C7": ClaimRecord(
            claim_id="C7",
            text="Reference-free selection",
            experiments=["EXP-20261003-LM-1"],
            result_files="paper/tables/T_selection_reference_free.md",
            status="confirmed",
            reproduced_by="rerun directed by GB, unsigned",
        ),
    }


def test_reproduced_claims_are_submission_eligible(sample_claims):
    sections = {"04_results.md": "Results for C5 (reproduced) and C6 (reproduced)."}
    findings = check_submission_eligibility(sample_claims, sections)
    c5_findings = [f for f in findings if "C5" in f.message]
    c6_findings = [f for f in findings if "C6" in f.message]
    assert any(f.severity == Severity.PASS for f in c5_findings)
    assert any(f.severity == Severity.PASS for f in c6_findings)
    assert not any(f.severity == Severity.ERROR for f in findings)


def test_non_reproduced_claims_flagged_if_claimed_submission_ready(sample_claims):
    sections = {"04_results.md": "Claim C4 (reproduced-computational) is submission-ready."}
    findings = check_submission_eligibility(sample_claims, sections)
    errors = [f for f in findings if f.severity == Severity.ERROR]
    assert any("C4" in f.message and "submission-ready" in f.message for f in errors)


def test_status_mismatch_detected(sample_claims):
    # Text falsely says C4 is reproduced
    sections = {"04_results.md": "Claim C4 (reproduced) lifts AUPRC ratio."}
    findings = check_manuscript_claim_mappings(sample_claims, sections)
    errors = [f for f in findings if f.category == "STATUS_MISMATCH"]
    assert len(errors) == 1
    assert "C4" in errors[0].message
    assert "reproduced-computational" in errors[0].message


def test_status_matches_pass(sample_claims):
    sections = {
        "04_results.md": (
            "C4 (reproduced-computational) showed lift.\n"
            "C5 (reproduced) showed lift.\n"
            "C7 (confirmed) showed reference-free deficit.\n"
            "C1 (draft) was exploratory."
        )
    }
    findings = check_manuscript_claim_mappings(sample_claims, sections)
    errors = [f for f in findings if f.severity == Severity.ERROR]
    passes = [f for f in findings if f.severity == Severity.PASS]
    assert len(errors) == 0
    assert len(passes) == 4


def test_missing_mapping_detected(sample_claims):
    # C9 does not exist in CLAIMS.md
    sections = {"04_results.md": "Claim C9 (confirmed) is novel."}
    findings = check_manuscript_claim_mappings(sample_claims, sections)
    errors = [f for f in findings if f.category == "MISSING_MAPPING" and f.severity == Severity.ERROR]
    assert len(errors) == 1
    assert "C9" in errors[0].message


def test_multi_digit_missing_mapping_detected(sample_claims):
    sections = {"04_results.md": "Claim C10 (confirmed) is not in the ledger."}
    findings = check_manuscript_claim_mappings(sample_claims, sections)
    errors = [f for f in findings if f.category == "MISSING_MAPPING" and f.severity == Severity.ERROR]
    assert len(errors) == 1
    assert "C10" in errors[0].message


def test_claim_result_files_must_resolve(tmp_path):
    record = ClaimRecord("C10", "text", ["EXP-20261101-LD-1"], "`REPORT.md`", "draft", "-")
    missing = check_claim_result_files({"C10": record}, tmp_path)
    assert any(f.severity == Severity.ERROR for f in missing)
    result = tmp_path / "benchmarks" / "results" / "EXP-20261101-LD-1" / "REPORT.md"
    result.parent.mkdir(parents=True)
    result.write_text("result", encoding="utf-8")
    found = check_claim_result_files({"C10": record}, tmp_path)
    assert not any(f.severity == Severity.ERROR for f in found)


def test_source_note_paths_are_checked(tmp_path):
    (tmp_path / "paper" / "tables").mkdir(parents=True)
    (tmp_path / "paper" / "tables" / "present.md").write_text("table", encoding="utf-8")
    sections = {"04_results.md": "x <!-- src: paper/tables/present.md; paper/tables/missing.md -->"}
    findings = check_source_note_paths(sections, tmp_path)
    errors = [f for f in findings if f.severity == Severity.ERROR]
    assert len(errors) == 1
    assert "paper/tables/missing.md" in errors[0].message


def test_stale_experiment_id_detected(tmp_path, sample_claims):
    repo = tmp_path
    (repo / "experiments").mkdir()
    # Create valid experiment files except EXP-20261003-LM-1
    (repo / "experiments" / "EXP-20260925-LM-1.md").write_text("# Record", encoding="utf-8")
    (repo / "experiments" / "EXP-20260925-LM-2.md").write_text("# Record", encoding="utf-8")
    (repo / "experiments" / "EXP-20260926-LM-1.md").write_text("# Record", encoding="utf-8")
    (repo / "experiments" / "EXP-20261002-LM-1.md").write_text("# Record", encoding="utf-8")

    sections = {"04_results.md": "Results cite EXP-20261003-LM-1."}
    findings = check_experiment_ids(sample_claims, sections, repo)
    errors = [f for f in findings if f.category == "STALE_EXP_ID" and f.severity == Severity.ERROR]
    assert any("EXP-20261003-LM-1" in f.message for f in errors)


def test_number_provenance_check():
    # Paragraph with quantitative result and source note
    good_sections = {
        "04_results.md": (
            "Adding motif prior raised AUPRC ratio by +0.182 (95% CI 0.138-0.227, n = 20, p = 1.4e-7). "
            "<!-- src: paper/tables/T_motif_lift_real.md -->"
        )
    }
    findings_good = check_generated_number_provenance(good_sections)
    assert any(f.severity == Severity.PASS for f in findings_good)
    assert not any(f.severity == Severity.WARNING for f in findings_good)

    # Paragraph with quantitative result but missing source note
    bad_sections = {
        "04_results.md": "Adding motif prior raised AUPRC ratio by +0.182 (95% CI 0.138-0.227, n = 20, p = 1.4e-7)."
    }
    findings_bad = check_generated_number_provenance(bad_sections)
    warnings = [f for f in findings_bad if f.category == "MISSING_PROVENANCE"]
    assert len(warnings) == 1


@needs_manuscript
def test_full_repo_paper_audit_runs_deterministically():
    repo_root = Path(__file__).resolve().parents[1]
    findings = run_paper_audit(repo_root)
    assert isinstance(findings, list)
    assert len(findings) > 0
    # Confirm no fatal errors in current working draft
    errors = [f for f in findings if f.severity == Severity.ERROR]
    assert len(errors) == 0, f"Found unexpected audit errors: {errors}"


def test_manuscript_assembler_uses_explicit_order_and_check_mode(tmp_path):
    section_dir = tmp_path / "paper" / "manuscript" / "sections"
    section_dir.mkdir(parents=True)
    for index, name in enumerate(SECTION_FILES):
        (section_dir / name).write_text(f"section {index}\n", encoding="utf-8")
    expected = "\n\n---\n\n".join(f"section {i}" for i in range(len(SECTION_FILES))) + "\n"
    assert assemble_manuscript(tmp_path) == expected
    # A fresh checkout has no ignored paper/build artifact.  Default --check
    # verifies that the source sections assemble without requiring that file.
    assert manuscript_main(["--repo-root", str(tmp_path), "--check"]) == 0
    out = tmp_path / "paper" / "build" / "manuscript.md"
    assert manuscript_main(["--repo-root", str(tmp_path), "--out", str(out), "--check"]) == 1
    assert manuscript_main(["--repo-root", str(tmp_path), "--out", str(out)]) == 0
    assert manuscript_main(["--repo-root", str(tmp_path), "--out", str(out), "--check"]) == 0
    out.write_text("stale\n", encoding="utf-8")
    assert manuscript_main(["--repo-root", str(tmp_path), "--out", str(out), "--check"]) == 1


def test_submission_mode_passes_when_all_claims_reproduced():
    claims = {
        "C5": ClaimRecord("C5", "text", ["EXP-1"], "`R.md`", "reproduced", "second person"),
        "C6": ClaimRecord("C6", "text", ["EXP-2"], "`R.md`", "reproduced", "second person"),
    }
    findings = check_submission_eligibility(claims, {}, submission_mode=True)
    assert not any(f.severity == Severity.ERROR for f in findings)
    assert len([f for f in findings if f.severity == Severity.PASS]) == 2


def test_submission_mode_fails_and_names_all_non_reproduced_claims(sample_claims):
    # sample_claims contains C1 (draft), C4 (reproduced-computational), C5 (reproduced), C6 (reproduced), C7 (confirmed)
    sections = {"results.md": "The submitted narrative cites C1, C4, C5, C6 and C7."}
    findings = check_submission_eligibility(sample_claims, sections, submission_mode=True)
    errors = [f for f in findings if f.severity == Severity.ERROR]
    # Exactly C1, C4, C7 should fail
    error_cids = {f.location.split(":")[-1] for f in errors}
    assert error_cids == {"C1", "C4", "C7"}
    for err in errors:
        assert "Rule 3" in err.message
        assert "reproduction pending" in err.message


def test_submission_mode_does_not_block_excluded_ledger_claims(sample_claims):
    sections = {"results.md": "The submitted narrative cites C5 and C6 only."}
    findings = check_submission_eligibility(sample_claims, sections, submission_mode=True)
    assert not any(f.severity == Severity.ERROR for f in findings)
    excluded = {
        f.location.split(":")[-1]
        for f in findings
        if f.severity == Severity.INFO and "not cited by this manuscript output" in f.message
    }
    assert excluded == {"C1", "C4", "C7"}


def test_submission_mode_ignores_claims_cited_only_in_source_comments(sample_claims):
    # HTML source comments are stripped before posting, so a draft claim named only there is not cited.
    sections = {"results.md": "The narrative cites C5 and C6. <!-- history: C1 was dropped, C7 confirmed then -->\n"
                              "<!--\nheader note: C4 and C1 left out\n-->\n"}
    findings = check_submission_eligibility(sample_claims, sections, submission_mode=True)
    assert not any(f.severity == Severity.ERROR for f in findings)


def test_submission_mode_still_fails_on_a_draft_claim_in_visible_text(sample_claims):
    sections = {"results.md": "Visible C1 here. <!-- src: x -->"}
    findings = check_submission_eligibility(sample_claims, sections, submission_mode=True)
    assert {f.location.split(":")[-1] for f in findings if f.severity == Severity.ERROR} == {"C1"}


def test_render_public_strips_comments_without_leaving_space_before_punctuation():
    from grnbench.manuscript import render_public

    text = ("<!--\nheader\n-->\n\n# T\n\nGain for X only <!-- src: a -->. Runs (Table 1) <!-- src: b -->; "
            "a <!-- c --> b, sessions <!-- d -->) end.\n\nNext paragraph.\n")
    out = render_public(text)
    assert "<!--" not in out and "-->" not in out
    assert "only." in out and "(Table 1);" in out and "a b," in out and "sessions)" in out
    assert "\n\nNext paragraph." in out


@needs_manuscript
def test_paper_checker_main_submission_mode_passes_on_the_v1_manuscript():
    from grnbench.paper_checker import main as checker_main

    repo_root = Path(__file__).resolve().parents[1]
    assert checker_main(["--repo-root", str(repo_root)]) == 0
    # V1 (D-063) cites only reproduced claims in visible text; draft ids left in source comments do not count.
    assert checker_main(["--repo-root", str(repo_root), "--submission"]) == 0


@needs_manuscript
def test_manuscript_main_submission_flag_passes_on_the_v1_manuscript():
    repo_root = Path(__file__).resolve().parents[1]
    assert manuscript_main(["--repo-root", str(repo_root), "--submission", "--check"]) == 0


@needs_manuscript
def test_public_v1_manuscript_has_no_space_before_punctuation_and_numbers_tables_from_one():
    import re

    from grnbench.manuscript import assemble_manuscript, render_public

    repo_root = Path(__file__).resolve().parents[1]
    public = render_public(assemble_manuscript(repo_root))
    spaced = re.findall(r"\S{1,20}[ \t]+[.,;:)](?=\s|$)", public)
    assert not spaced, spaced[:5]
    tables = sorted({int(n) for n in re.findall(r"\bTable (\d+)\b", public)})
    assert tables == list(range(1, len(tables) + 1)), tables
