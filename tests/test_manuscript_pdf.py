"""The PDF source must never leak working notes or hide an unfilled marker (the reader of the PDF is a co-author)."""
from grnbench.manuscript import SECTION_FILES, pdf_source


def test_pdf_source_strips_comments_and_flags_markers(tmp_path):
    sections = tmp_path / "paper" / "manuscript" / "sections"
    sections.mkdir(parents=True)
    for name in SECTION_FILES:
        (sections / name).write_text(f"# {name}\n\nText <!-- hidden note --> here.\n", encoding="utf-8")
    (sections / "00_front_abstract.md").write_text("Funding: [DETAIL NEEDED: who pays].\n", encoding="utf-8")
    (sections / "06_references.md").write_text(
        "# References\n\nA. First 2020. doi:10.1/x\nB. Second 2021.\n", encoding="utf-8")
    (sections / "fig1_caption.md").write_text("**Figure 1.** Flow.\n<!-- spec -->\n", encoding="utf-8")
    (tmp_path / "paper" / "figures").mkdir()
    (tmp_path / "paper" / "figures" / "fig1_workflow.pdf").write_bytes(b"%PDF")

    text = pdf_source(tmp_path)

    assert "hidden note" not in text and "spec" not in text
    assert "==[DETAIL NEEDED: who pays]==" in text
    assert "A. First 2020. <https://doi.org/10.1/x>\n\nB. Second 2021." in text
    assert "fig1_workflow.pdf" in text and "**Figure 1.** Flow." in text
    assert "==[DETAIL NEEDED: caption file fig2_caption.md is missing]==" in text
    assert "==[DETAIL NEEDED: image paper/figures/fig_motif_lift.pdf is missing]==" in text
    assert text.index("# Figures") < text.index("# References")
