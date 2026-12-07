"""The screens of the interface: names, order, groups and the plain-language text of each header.

Pure data, free of Streamlit, so the app, the sidebar and the tests share one list. ``key`` is the label the
sidebar shows and the value kept in ``st.session_state["step"]``.
"""
from __future__ import annotations

from dataclasses import dataclass

QUICK = "Quick run"
DATA = "1 · Data"
PROFILE = "2 · Profile"
PIPELINE = "3 · Pipeline"
COMPARE = "4 · Compare pipelines"
CLEAN = "5 · Clean"
MODELS = "6 · Models"
BENCHMARK = "7 · Benchmark"
EXPLORE_DATA = "Explore data"
EXPLORE_RESULTS = "Explore results"

START, WORKFLOW, EXPLORE = "Start here", "Step by step", "Explore"


@dataclass(frozen=True)
class Step:
    key: str
    group: str
    icon: str            # a Material symbol name
    title: str           # the headline of the page
    lede: str            # one or two sentences under it
    optional: bool = False

    @property
    def short(self) -> str:
        """The name in the menu without its number or the word Explore: ``Pipeline``, ``Benchmark``, ``Results``."""
        name = self.key.split(" · ", 1)[-1]
        return name.removeprefix("Explore ").capitalize() if self.group == EXPLORE else name


STEPS: tuple[Step, ...] = (
    Step(QUICK, START, "bolt", "Quick run",
         "Cleans the counts with the fixed default pipeline, runs every selected model on the same matrix, and "
         "scores the models when a reference network is supplied. Each step can be repeated with full control "
         "in the workflow."),
    Step(DATA, WORKFLOW, "upload_file", "Input data",
         "h5ad, 10x (.h5 or folder), loom, CSV or TSV. README files and accession pages, when given, are parsed "
         "for the protocol, the organism and the experimental design."),
    Step(PROFILE, WORKFLOW, "monitoring", "Dataset profile",
         "Size, protocol, batches, cell types and quality, measured from the counts and read from the supplied "
         "metadata. The profile determines the cleaning decisions in the next step."),
    Step(PIPELINE, WORKFLOW, "tune", "Cleaning pipeline",
         "Each decision is resolved against a cited knowledge base using the dataset profile. Uncertain "
         "decisions are flagged, and any choice can be overridden."),
    Step(COMPARE, WORKFLOW, "compare_arrows", "Pipeline comparison",
         "The recommended pipeline and single-change alternatives are run on this dataset and measured. With a "
         "reference network, the pipeline is selected on one half of the reference and evaluated on the other "
         "half, so it is never scored on the links it was selected on.", optional=True),
    Step(CLEAN, WORKFLOW, "cleaning_services", "Cleaning",
         "The pipeline is applied once per cellular context. Input files are never modified."),
    Step(MODELS, WORKFLOW, "hub", "Network inference",
         "Every model receives the same cleaned matrix and returns a ranked list of regulator → target links."),
    Step(BENCHMARK, WORKFLOW, "leaderboard", "Benchmark",
         "Each model's ranked links are scored against a reference network of known regulatory interactions."),
    Step(EXPLORE_DATA, EXPLORE, "scatter_plot", "Explore data",
         "Cells and genes before and after cleaning."),
    Step(EXPLORE_RESULTS, EXPLORE, "share", "Explore results",
         "Top-ranked links per model, the network drawn, agreement between models, precision–recall and "
         "recovery per transcription factor."),
)
LABELS = [s.key for s in STEPS]
BY_KEY = {s.key: s for s in STEPS}
GROUPS = (START, WORKFLOW, EXPLORE)
WORKFLOW_KEYS = [s.key for s in STEPS if s.group == WORKFLOW]


def position(key: str) -> tuple[int, int] | None:
    """(index, total) of a step inside the guided workflow, or None for the other screens."""
    return (WORKFLOW_KEYS.index(key) + 1, len(WORKFLOW_KEYS)) if key in WORKFLOW_KEYS else None
