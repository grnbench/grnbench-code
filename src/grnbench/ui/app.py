"""grnbench interface: clean single-cell data for GRN inference, run models, compare.

Launch with ``grnbench ui`` (or ``streamlit run src/grnbench/ui/app.py``).
Every screen is a thin layer over the library: a cleaning can be reproduced
from the command line with the ``grnbench prep`` commands the interface shows
(the Clean screen shows one command per context). They use the work-folder
paths, so they reproduce on the same machine or after the paths are rewritten.
The plan is written as ``plan.json`` in the cleaning output folder (and offered
as a download on the pipeline screen) before any context runs: it records the
choices, not that they succeeded; the per-context outcome and commands are in
``contexts.json``. No grnbench command or screen reads ``plan.json`` back (the
library can: ``PrepPlan.load``).
"""
from __future__ import annotations

from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

from grnbench import __version__
from grnbench.report import code_span, md_escape
from grnbench.ui import catalog, logic, steps, style, theme
from grnbench.ui.steps import (BENCHMARK, CLEAN, COMPARE, DATA, EXPLORE_DATA, EXPLORE_RESULTS, MODELS, PIPELINE,
                               PROFILE, QUICK)

st.set_page_config(
    page_title="GRNBench", page_icon=":material/hub:", layout="wide", initial_sidebar_state="auto",
    menu_items={"About": f"**GRNBench {__version__}** - context-aware data cleaning for gene regulatory network "
                         "inference. Every number on these pages comes from the library; the commands shown "
                         "next to the results reproduce them."})
S = st.session_state
# Streamlit forgets the value of every widget that is not drawn in a run, so changing page used to wipe what
# had been typed or ticked. Writing a key back before its widget is drawn keeps it (no streamlit version needed).
KEPT_INPUTS = ("quick_source", "quick_pathbox", "quick_orientation", "quick_preset", "quick_screen",
               "quick_goal", "data_source", "data_pathbox", "data_orientation", "data_urls", "data_notes",
               "data_dorothea", "data_goal", "models_preset", "quick_allow_mixed", "quick_mixed_reason",
               "data_allow_mixed", "data_mixed_reason", "cmd_shell")
for _key in KEPT_INPUTS:
    if _key in S:
        S[_key] = S[_key]
S.setdefault("step", QUICK)

DOWNSTREAM = ["screen", "records", "resolved_tfs", "resolved_tf_provenance", "selected_tf_snapshot",
              "runs", "bench", "bench_on", "reference_warning", "screen_reference"]
# A pipeline edit drops what depends on the plan, but not the held-out split of an adopted screening: the edited
# plan still descends from the pipeline that was chosen on the selection half, so only the other half is fair.
PLAN_EDIT_DOWNSTREAM = [k for k in DOWNSTREAM if k != "screen_reference"]
TYPED = "set by the user in the interface"      # the reason of a value typed in a box of step 3


class PageDone(Exception):
    """Raised by a screen that has nothing more to draw (``st.stop()`` would also skip the sidebar menu)."""


def goto(step: str) -> None:
    """Button callback: show another screen on the next run."""
    S["step"] = step


def empty_state(icon: str, title: str, text: str, primary: tuple[str, str], secondary: tuple[str, str] | None = None):
    """A screen that has nothing to show yet says why and offers the way forward, then stops the page."""
    with st.container(border=True, key="empty-state"):
        st.markdown(f"## :material/{icon}:")
        st.markdown(f"### {title}")
        st.markdown(text)
        _, c1, c2, _ = st.columns([1, 1.4, 1.4, 1] if secondary else [1.2, 1.6, 0.01, 1.2])
        c1.button(primary[0], on_click=goto, args=(primary[1],), type="primary", key="empty-primary",
                  width="stretch")
        if secondary:
            c2.button(secondary[0], on_click=goto, args=(secondary[1],), key="empty-secondary", width="stretch")
    raise PageDone


def reset_session() -> None:
    """Forget this session's data, plan and results (the output folder stays); files on disk are not touched."""
    for key in [k for k in S.keys() if k != "base"]:
        del S[key]
    S["step"] = QUICK


def need_data() -> None:
    if S.get("plan") is None:
        empty_state("upload_file", "No dataset yet",
                    "Load a dataset in step 1, or run the built-in demo from Quick run.",
                    ("Load my data", DATA), ("Try the demo", QUICK))


def need_cleaned() -> None:
    if S.get("records") is None:
        empty_state("cleaning_services", "The data has not been cleaned yet",
                    "Models run on cleaned data. Clean it here, or let the quick run do everything at once.",
                    ("Clean the data", CLEAN), ("Quick run", QUICK))


def need_models() -> None:
    if S.get("runs") is None:
        empty_state("hub", "No model has been run yet",
                    "Run at least one model to see scores and networks here.",
                    ("Run models", MODELS), ("Quick run", QUICK))


def footer(back: str | None = None, forward: tuple[str, str, bool] | None = None, alt: tuple[str, str] | None = None,
           *, blocked: bool = False) -> None:
    """Bottom of a workflow screen: where you came from, an alternative, where to go next (``(label, step, ready)``;
    ``blocked`` disables it when the next step has nothing to work on)."""
    st.markdown('<div class="gb-foot"></div>', unsafe_allow_html=True)
    left, mid, right = st.columns([1.2, 1.5, 1.5])
    if back:
        left.button(f"Back: {back}", on_click=goto, args=(back,), icon=":material/arrow_back:", key="foot-back",
                    width="stretch")
    if alt:
        mid.button(alt[0], on_click=goto, args=(alt[1],), key="foot-alt", width="stretch")
    if forward:
        label, target, ready = forward
        right.button(label, on_click=goto, args=(target,), icon=":material/arrow_forward:", icon_position="right",
                     type="primary" if ready else "secondary", key="foot-next", width="stretch", disabled=blocked)


def show_commands(argvs) -> None:
    """The commands that reproduce a cleaning, quoted for the shell the person types into (PowerShell on Windows,
    bash elsewhere; a selector offers the others). A name one shell cannot carry safely is said, not mangled."""
    shell = st.radio("Shell", logic.SHELLS, format_func=logic.SHELL_NAMES.get, horizontal=True, key="cmd_shell",
                     index=logic.SHELLS.index(logic.default_shell()),
                     help="The same command written for each shell: quotes and special characters in a cell-type "
                          "name differ between them.")
    for argv in argvs:
        try:
            st.code(logic.shell_command(argv, shell), language=logic.SHELL_LANGUAGE[shell])
        except logic.ShellQuoteError as exc:
            st.warning(md_escape(exc))


def reset_downstream(*keys: str) -> None:
    for k in keys:
        S.pop(k, None)
    for k in [k for k in S.keys() if k.startswith("_") and k.endswith("_cache")]:
        S.pop(k, None)       # explorer caches: whatever was drawn from the old data or edges is stale


def warn_if_forced() -> None:
    """Say, wherever cleaned data or its results are shown, which contexts went past failed QC gates."""
    notes = logic.forced_gate_notes(S.get("records"))
    if notes:
        st.warning("\n".join(f"- {md_escape(n)}" for n in notes) + "\n\nThe default QC refuses this data; "
                   "results from it are not comparable with a clean run.", icon=":material/gpp_maybe:")


def force_gate_card(plan, recs) -> None:
    """After a cleaning refused by failed QC gates: the gates, why the plan refuses by default, and the box that sets
    the plan's ``force`` decision (what ``grnbench prep --force`` sets). Off by default."""
    from grnbench.autoprep import failing_gates
    dec = plan.decisions.get("force")
    refused = any("QC gate failure" in (r["error"] or "") for r in recs or [])
    if dec is None or not (refused or dec.value):
        return
    with st.container(border=True, key="card-force"):
        st.markdown("**The cleaning stops at these failed QC gates:**")
        for g in failing_gates(S["diag"].qc, plan.value("mito_fail")):
            st.markdown(f"- {code_span(g.name)}: {md_escape(g.detail)}")
        st.caption("Why the plan refuses by default: " + md_escape(dec.auto_reason or dec.reason))
        on = st.checkbox("Proceed past the failed QC gate(s) anyway", value=bool(dec.value), key="force_gates",
                         help="Sets the plan's decision “Proceed past failed QC gates” (grnbench prep --force). The "
                              "manifest, every report and the exact commands record it, with the gates.")
        if on != bool(dec.value):
            plan.set("force", on, TYPED)
            reset_downstream("records", "resolved_tfs", "resolved_tf_provenance", "runs", "bench", "bench_on")
            st.rerun()
        if dec.value:
            st.caption(":orange[Press Run cleaning again: it goes past these gates, and every report says so.]")


def scoring_screen():
    """What ``logic.reference_for_scoring`` needs of the screening: the screening itself, or only the reference split
    kept from an adopted one (the screening is dropped when the adopted pipeline is edited)."""
    if S.get("screen"):
        return S["screen"]
    return {"reference": S["screen_reference"]} if S.get("screen_reference") else None


def cached(name: str, key, make, what: str = "Working..."):
    """Compute ``make()`` once per ``key`` in this session (the explorer tabs redraw on every widget change).

    The spinner is drawn in the sidebar: the heavy blocks run inside tab panes that are not on screen."""
    cache = S.setdefault(f"_{name}_cache", {})
    if key not in cache:
        with status_box, st.spinner(what):
            cache[key] = make()
    return cache[key]


def err_text(exc) -> str:
    """An exception as a markdown-safe sentence for a person: no Python class name, no long path of this computer."""
    return md_escape(logic.plain_error(exc, (S.get("workdir"), S.get("base"))))


@contextmanager
def guarded(what: str):
    """One heavy tab failing must not blank the page: say what failed and let the other tabs work."""
    try:
        yield
    except Exception as exc:  # noqa: BLE001 - shown to the person, not hidden
        st.error(f"Could not {what}: {err_text(exc)}")


def save_upload(upload, folder: Path) -> Path:
    """The uploaded file under a safe name inside ``folder``; the same upload seen again reuses its file."""
    return logic.write_upload(folder, upload.name, upload.getbuffer())


def read_upload(what: str, parse, path):
    """``parse(path)`` for an uploaded TF list or reference network; a bad file gets one red line, not a traceback."""
    try:
        return parse(path)
    except Exception as exc:  # noqa: BLE001 - UnicodeDecodeError, EmptyDataError, TFListError, missing columns, a corrupt .gz ...
        st.error(f"Could not read {md_escape(Path(path).name)} as {what}: {err_text(exc)}")
        raise PageDone from None



SOURCES = ["Demo dataset", "Upload a file", "File or folder path"]
PRESET_HELP = {
    "Fast (seconds)": "Correlation and information-theory models that finish in seconds. The right start for a first look.",
    "Fast, including extras": "The same, plus the extra fast models that have not been scored on real data yet.",
    "Recommended by the engine": "The engine's own pick for this dataset. It can include models that take many minutes.",
    "Everything available": "Every model that can run on this computer. This can take hours on a real dataset.",
    "None": "Tick the models you want yourself in the list below.",
}


def pick_dataset(key: str):
    """Dataset chooser shared by the quick run and step 1: ``(data_path, tf_path, gold_path)``."""
    source = st.radio("Dataset", SOURCES, horizontal=True, key=f"{key}_source", label_visibility="collapsed")
    data_path = tf_path = gold_path = None
    if source == "Demo dataset":
        data_path = S.get("demo_paths", {}).get("counts")
        if data_path:
            tf_path, gold_path = S["demo_paths"]["tfs"], S["demo_paths"]["gold"]
            st.success(f"Demo dataset ready: {S.get('demo_info', 'synthetic counts')}.", icon=":material/check_circle:")
        else:
            st.markdown("Synthetic counts with a known regulatory network: two batches, three cell types, and "
                        "deliberately damaged cells, empty droplets and doublets for the cleaning to remove.")
            if st.button("Create the demo dataset", key=f"{key}_demo", type="primary", icon=":material/science:"):
                from grnbench.demo import write_demo
                with st.spinner("Writing the demo dataset..."):
                    S["demo_paths"] = write_demo(Path(base) / "demo")
                    S["demo_info"] = logic.demo_summary(S["demo_paths"])
                st.rerun()
    elif source == "Upload a file":
        up = st.file_uploader("Counts file", type=["h5ad", "h5", "loom", "csv", "tsv", "txt", "gz"], key=f"{key}_upload",
                              help="h5ad, 10x .h5, loom, csv, tsv or txt (also gzipped), up to 200 MB. For a larger "
                                   "file, or a 10x folder, choose 'File or folder path'.")
        if up:
            data_path = save_upload(up, Path(base) / "uploads")
        name = up.name if up else ""
    else:
        text = st.text_input("Path to the data", key=f"{key}_pathbox", placeholder="~/data/my_dataset.h5ad",
                             help="A .h5ad, 10x .h5, .loom, .csv, .tsv or .txt file (the tables also gzipped), or a 10x "
                                  "folder (matrix.mtx, barcodes, features), on the computer that runs GRNBench.")
        data_path = logic.clean_path(text)
        name = data_path.name if data_path else ""      # the quotes of "Copy as path" are not part of the suffix
        if data_path and not data_path.exists():
            st.error("There is nothing at that path: check the spelling, and that it is on the computer running "
                     "GRNBench.", icon=":material/folder_off:")
            data_path = None
    # the layout question only makes sense for a text table: shown once a .csv/.tsv/.txt (or gzipped) is chosen
    if source != "Demo dataset" and name.strip().lower().removesuffix(".gz").endswith((".csv", ".tsv", ".txt")):
        with st.expander("CSV / TSV layout", icon=":material/table_rows:"):
            st.selectbox("CSV / TSV layout", ["auto", "genes_x_cells", "cells_x_genes"], key=f"{key}_orientation",
                         help="Only for .csv/.tsv tables. auto detects it and refuses to guess; pick genes_x_cells "
                              "(rows are genes, the usual GEO layout) or cells_x_genes when it asks you to.")
    return data_path, tf_path, gold_path


def mixed_lock(key: str) -> tuple[dict, str | None]:
    """The double lock of D-038 under the dataset chooser: ``(keyword arguments, what is missing)``.

    A sample that mixes species is refused; going on anyway (not advised) takes the box ticked AND a reason
    typed. Until both are filled the run button stays disabled."""
    with st.expander("Mixed-species sample (refused by default)", icon=":material/report:",
                     expanded=bool(S.get(f"{key}_allow_mixed") or S.get(f"{key}_mixed_reason"))):
        st.caption("A sample that mixes human and mouse is refused: split it by species and run each part. "
                   "Ensembl ids next to gene symbols in one species are fine. To go on anyway with a mixed-species "
                   "sample (not advised), tick the box and say why; both are recorded in the run's manifest, "
                   "report and diagnostics.")
        allow = st.checkbox("Go on with a mixed-species sample anyway (not advised)", key=f"{key}_allow_mixed")
        reason = st.text_input("Why this sample is still usable (recorded)", key=f"{key}_mixed_reason",
                               placeholder="e.g. barnyard control: only the species-mixing rate is read")
    return logic.mixed_lock(allow, reason)


def model_picker(key: str, recommended=(), *, all_regulators: bool = False) -> list[str]:
    """A preset, a one-line summary and, in an expander, the full table; returns the available models ticked."""
    from grnbench.infer import list_methods

    table = catalog.model_table(list_methods(), recommended, S.get("user_methods", set()),
                                all_regulators=all_regulators)
    # Always open on the fast preset (like the Quick run): the engine's own recommendation includes tree
    # ensembles that take tens of minutes per context, and this page is busy until every job ends.
    preset = st.radio("Start from", catalog.PRESETS, horizontal=True, key=f"{key}_preset", index=0)
    st.caption(PRESET_HELP[preset])
    ticked = set(catalog.preset_selection(table, preset, recommended))
    if preset != "None":     # your own models ride along with every preset except "None"
        ticked |= set(S.get("user_methods", set())) & set(table.loc[table["available"], "method"])
    shown = table.assign(run=table["method"].isin(ticked))
    with st.expander("Choose individual models", icon=":material/tune:"):
        tiers = st.multiselect("Show", list(catalog.TIERS), default=list(catalog.TIERS), key=f"{key}_tiers",
                               help="default: the engine's default set (what `--methods available` runs); extra: "
                               "registered but off by default, never scored on real data; yours: a model you registered")
        shown = shown[shown["tier"].isin(tiers)]
        edited = st.data_editor(
            shown, hide_index=True, key=f"{key}_editor_{preset}_{'-'.join(tiers)}",
            disabled=[c for c in shown.columns if c != "run"], height=theme.table_height(len(shown), 700),
            column_order=["run", "method", "family", "tier", "speed", "available", "why not available", "what it is"],
            column_config={"run": st.column_config.CheckboxColumn("run", help="tick the models to run"),
                           "what it is": st.column_config.TextColumn(width="large")})
        st.caption("Speeds are indicative for about 1,000 genes x 1,500 cells and grow with the number of genes. "
                   "Models marked *extra* were never scored on real data.")
    chosen = edited.loc[edited["run"] & edited["available"], "method"].tolist()
    chosen += [m for m in ticked if m not in set(shown["method"]) and m not in chosen]
    words = {"seconds": "fast", "about a minute": "about a minute each", "minutes or more": "slow (minutes or more)",
             "unknown speed": "of unknown speed"}
    speeds = table.set_index("method").loc[chosen, "speed"].value_counts() if chosen else pd.Series(dtype=int)
    slow = [m for m in chosen if table.set_index("method").loc[m, "speed"] == catalog.SPEED_LABEL[2]]
    if slow:
        st.warning(f"{', '.join(md_escape(m) for m in slow)}: minutes or more for each context (tens of minutes to hours on thousands of "
                   "cells), and this page is busy until every job ends. Untick them for a first look.")
    st.caption(f"{logic.plural(len(chosen), 'model')} selected"
               + (": " + ", ".join(f"{n} {words[k]}" for k, n in speeds.items()) if len(speeds) else "") + ".")
    return chosen


# -- sidebar ------------------------------------------------------------------------ #
GLOSSARY = {
    "TF (transcription factor)": "a gene whose protein switches other genes on or off: the possible regulators of a network.",
    "Network model": "a method that ranks TF -> gene links by how strongly the data suggest the TF regulates the gene.",
    "Reference network": "TF -> gene links known from the literature or from experiments, used to score the models.",
    "Context": "the cells one network is built from: all cells pooled, or one cell type at a time.",
    "Selection half / evaluation half": "the reference is split in two: one half helps choose the cleaning pipeline, "
                                        "the other half is only used to score the models, so they are never graded "
                                        "on links the pipeline was picked on.",
    "AUPRC ratio": "area under the precision-recall curve divided by what a random ranking gets. 1 = random; "
                   "10 = ten times better than random at putting true links first.",
    "EPR": "early precision ratio: the share of true links among the top k predictions (k = number of reference "
           "links found), divided by the random value.",
    "AUROC": "area under the ROC curve. 0.5 = random, 1 = perfect.",
    "Batch": "cells processed separately (run, donor, lane...) whose technical differences can look like biology.",
    "Doublet": "a droplet that captured two cells: it looks like one cell with mixed identity.",
}


def environment_panel() -> None:
    """Optional tools of the engine (``grnbench env``). Read-only, and R starts only when the button is pressed."""
    st.caption("The cleaning engine's optional tools: R and its packages, Python and command-line extras. "
               "GRNBench installs nothing: a missing tool shows the command to run yourself.")
    if st.button("Check R", key="env-check", icon=":material/search:", width="stretch",
                 help="Starts R to list its packages (about a second). Nothing starts R until you press it."):
        from grnbench import rbridge
        with st.spinner("Asking R which packages it has..."):
            S["env_report"] = rbridge.environment_report(fresh=True)    # pressing the button means: ask R now
    rows = S.get("env_report")
    if rows is None:
        st.caption("Not checked in this session yet.")
        return
    no_r = not rows[0]["found"]                     # the first row is R itself
    for row in rows:
        mark = ":green[:material/check_circle:]" if row["found"] else ":red[:material/cancel:]"
        detail = " · ".join(x for x in (row["version"], row["source"]) if x)
        st.markdown(f"{mark} **{md_escape(row['tool'])}**" + (f" {md_escape(detail)}" if detail else ""))
        needed = "needed for: " + (", ".join(row["used_for"]) or "-")
        if row["found"]:
            if row["install"]:                      # R found, but other candidates were skipped: say why
                st.code(row["install"], language=None)   # paths verbatim, not read as markdown
        elif no_r and row["tool"].startswith("r:"):
            st.caption(f"{needed}; install R first (above)")
        elif row["install"]:
            st.caption(needed)
            st.code(row["install"], language="r" if row["tool"].startswith("r:") else "bash")


with st.sidebar:
    st.markdown(style.brand_html(), unsafe_allow_html=True)
    nav_slot = st.container()          # filled after the page ran, so the ticks show this run's progress
    st.divider()
    with st.popover("Glossary", icon=":material/menu_book:", width="stretch"):
        for term, meaning in GLOSSARY.items():
            st.markdown(f"**{term}**: {meaning}")
    with st.popover("Environment", icon=":material/memory:", width="stretch"):
        environment_panel()
    S.setdefault("base", str(Path.home() / "grnbench_runs"))
    with st.expander("Settings", icon=":material/settings:"):
        base = st.text_input("Output folder", key="base",
                             help="Demo data, uploads and every run are written here. Your own files are never changed.")
        if S.get("workdir"):
            st.caption(f"Current run: `{Path(str(S['workdir'])).name}`")
        st.button("Start over", on_click=reset_session,
                  icon=":material/restart_alt:", key="start-over", width="stretch",
                  help="Forget the data, plan and results of this session. Files already written stay on disk.")
    status_box = st.container()        # spinners of the explorer tabs appear here
base_error = None
try:
    base = str(logic.output_folder(base))     # expanded, created and checked: every later use can trust it
except ValueError as exc:
    base_error = str(exc)


def step_done(key: str) -> bool:
    """A step counts as done when it produced something: cleaned data, edges, scores."""
    value = S.get(key)
    if value is None:
        return False
    if key == "records":
        return any(r.get("processed") for r in value)
    if key == "runs":
        return "edges" in value and bool(value["edges"].notna().any())
    if key == "screen":
        return value.get("best") is not None
    if hasattr(value, "empty"):
        return not value.empty
    return True


def mark_seen(step: str) -> None:
    """Review screens (profile, pipeline) count as done once their content has been on screen."""
    S.setdefault("seen", set()).add(step)


def is_done(step: str) -> bool:
    return {QUICK: lambda: bool(S.get("quick_done")), DATA: lambda: step_done("plan"),
            PROFILE: lambda: PROFILE in S.get("seen", ()), PIPELINE: lambda: PIPELINE in S.get("seen", ()),
            COMPARE: lambda: step_done("screen"), CLEAN: lambda: step_done("records"),
            MODELS: lambda: step_done("runs"), BENCHMARK: lambda: step_done("bench")}.get(step, lambda: False)()


def render_nav() -> None:
    """The sidebar menu: three groups, a tick on what is finished, the current screen highlighted."""
    with nav_slot:
        group = None
        for i, item in enumerate(steps.STEPS):
            if item.group != group:
                group = item.group
                st.markdown(style.group_html(group), unsafe_allow_html=True)
            state = "cur" if item.key == S["step"] else ("done" if is_done(item.key) else "todo")
            if item.group == steps.WORKFLOW:
                icon = "check_circle" if state == "done" else ("arrow_circle_right" if state == "cur" else "radio_button_unchecked")
            else:
                icon = item.icon
            label = item.key + ("  :gray[optional]" if item.optional else "")
            st.button(label, key=f"nav-{state}-{i}", icon=f":material/{icon}:", on_click=goto, args=(item.key,),
                      width="stretch")


# -- 1 data --------------------------------------------------------------------------- #
def page_data() -> None:
    with st.container(border=True, key="card-data"):
        st.markdown(style.card_title_html(1, "Dataset", "Where are your raw counts?"), unsafe_allow_html=True)
        data_path, tf_path, gold_path = pick_dataset("data")
        goal = st.radio(
            "Network goal",
            ["pooled", "per_cell_type"],
            format_func=lambda value: (
                "One pooled network (all cells)" if value == "pooled"
                else "One network per eligible cell type"),
            horizontal=True, key="data_goal",
            help="The goal is fixed before pipeline comparison; candidates never mix pooled and cell-type truths.")
        lock, lock_problem = mixed_lock("data")
        mapping_up = st.file_uploader(
            "Ensembl ID to gene-symbol mapping (optional)",
            type=["tsv", "csv", "txt"], key="data_gene_mapping",
            help="Two columns: input gene ID and gene symbol. GRNBench fingerprints the file, "
                 "records the mapping provenance and refuses conflicting rows.")
    with st.expander("Metadata: README files, accessions, notes (optional)", icon=":material/description:"):
        st.caption("Text the engine reads to recognise the protocol, the organism and the design. It is combined with "
                   "what the count values themselves say, and the two are compared on the Profile page.")
        c1, c2 = st.columns(2)
        readmes = c1.file_uploader("README or metadata files", accept_multiple_files=True, key="data_readmes",
                                   type=["md", "txt", "json", "yaml", "yml", "rst"])
        urls = c2.text_area("Download pages or accessions", key="data_urls", placeholder="GSE123456",
                            help="One per line: GEO GSE..., Zenodo, CELLxGENE ...")
        notes = st.text_area("Notes about the experiment", key="data_notes",
                             placeholder="10x Chromium v3, human PBMC, two donors, sequenced in two runs...")
    with st.container(border=True, key="card-regulators"):
        demo_has_both = tf_path is not None and gold_path is not None
        st.markdown(style.card_title_html(2, "Regulators and reference network",
                                          "The demo dataset brings both: leave the boxes empty to use them." if demo_has_both
                                          else "Both are optional."), unsafe_allow_html=True)
        c1, c2 = st.columns(2)
        tf_up = c1.file_uploader("TF list", type=["txt", "tsv", "csv"], key="data_tf",
                                 help="The genes allowed to act as regulators: one gene symbol per line (.txt), "
                                      "or a .csv/.tsv with a symbol column.")
        ref_up = c2.file_uploader(
            "Reference network", type=["tsv", "csv", "txt", "gz"], key="data_ref",
            help=("Known links in three columns named context, source and target; every eligible cell type "
                  "needs its own context. Used to score models and to compare pipelines." if goal == "per_cell_type"
                  else "Known regulator -> target links, in two columns named source and target. Used to score "
                       "models and to compare pipelines."))
        if goal == "per_cell_type":
            # This pooled source can remain True in Streamlit session state after
            # the goal radio changes even though the disabled box looks inert.
            S["data_dorothea"] = False
        use_dorothea = c2.checkbox("No file? Download DoRothEA", key="data_dorothea",
                                   disabled=bool(gold_path or ref_up or goal == "per_cell_type"),
                                   help="A curated human reference network. Needs internet and the decoupler package. "
                                        "Not used when a reference network is already given; it is pooled truth, "
                                        "so it cannot score a per-cell-type goal.")
    if st.button("Analyse dataset", type="secondary" if S.get("plan") is not None else "primary",
                 disabled=data_path is None or lock_problem is not None, icon=":material/search_insights:"):
        work = logic.new_workdir(base)
        text_files = [save_upload(f, work / "context") for f in readmes or []]
        if tf_up:
            tf_path = save_upload(tf_up, work / "inputs")
        if ref_up:
            gold_path = save_upload(ref_up, work / "inputs")
        gene_mapping_path = (
            save_upload(mapping_up, work / "inputs") if mapping_up else None)
        from grnbench.tfs import load_tf_list
        tfs = read_upload("a TF list (one gene symbol per line)", load_tf_list, tf_path) if tf_path else None
        reference = None
        reference_by_context = None
        with st.spinner("Reading data, context and QC..."):
            if gold_path:
                if goal == "per_cell_type":
                    reference_by_context = read_upload(
                        "a context-specific reference (context, source and target columns)",
                        logic.read_pairs_by_context, gold_path)
                else:
                    reference = read_upload("a reference network (a source and a target column)", logic.read_pairs, gold_path)
            elif use_dorothea:
                try:
                    reference = logic.read_pairs("dorotheaABC")
                except Exception as exc:  # noqa: BLE001
                    st.warning(f"DoRothEA not available: {exc}")
            from grnbench.context import MixedNomenclatureError
            try:
                res = logic.analyze(data_path, text_files=text_files,
                                    urls=[u for u in urls.splitlines() if u.strip()],
                                    notes=notes or None, tf_list=tfs, orientation=S.get("data_orientation", "auto"),
                                    gene_mapping_path=gene_mapping_path, goal=goal,
                                    **lock)
            except MixedNomenclatureError as exc:      # D-038: the refusal in full, and where the lock is
                st.error(md_escape(exc), icon=":material/block:")
                st.caption("To go on anyway (not advised), open *Mixed-species sample* in card 1, "
                           "tick the box and say why.")
                raise PageDone from None
        reset_downstream(*DOWNSTREAM)
        S.update(workdir=work, data_path=str(data_path), tfs=tfs, reference=reference,
                 reference_by_context=reference_by_context,
                 gene_mapping_path=(str(gene_mapping_path) if gene_mapping_path else None),
                 diag=res["diag"], plan=res["plan"], user_choices={})
        st.success("Analysis done. Next: check what the engine found about your data.", icon=":material/task_alt:")
    elif data_path is None:
        st.caption("Choose a dataset in card 1 to enable the analysis.")
    elif lock_problem:
        st.caption(f"The analysis waits for both parts of the mixed-sample override: {lock_problem}.")
    if S.get("plan") is not None:
        for w in S["plan"].warnings:
            if w.startswith("MIXED NOMENCLATURE OVERRIDE"):
                st.warning(md_escape(w), icon=":material/report:")
        facts = logic.summarize_profile(S["plan"].profile)[:4]
        st.markdown(f"**Currently analysed:** {code_span(Path(str(S['data_path'])).name)}")
        cols = st.columns(4)
        for col, (label, value) in zip(cols, facts):
            col.metric(label, value, border=True)
    footer(forward=(f"Continue: {PROFILE}", PROFILE, S.get("plan") is not None))


# -- 2 profile ------------------------------------------------------------------------- #
QC_NOTES = {
    "detected genes": "Genes detected per cell. Cells left of the dashed line have too few and are removed as empty or damaged.",
    "log10 counts per cell": "Total counts per cell (log10). Cells right of the dashed line, if any, are removed as likely multiplets.",
    "% mitochondrial": "Share of counts from mitochondrial genes. High values mean a damaged cell; cells right of the dashed line are removed.",
    "composition": "Cells per cell type and batch. If a cell type sits in one batch only, batch and biology cannot be told apart.",
}
STATUS_ICON = {"pass": ":green[:material/check_circle:]", "warn": ":orange[:material/warning:]",
               "fail": ":red[:material/error:]"}


def page_profile() -> None:
    need_data()
    mark_seen(PROFILE)
    diag, plan = S["diag"], S["plan"]
    verdict = logic.quality_verdict(diag.qc)
    {"ok": st.success, "warn": st.warning, "fail": st.error}[verdict["level"]](
        verdict["headline"], icon={"ok": ":material/check_circle:", "warn": ":material/warning:",
                                   "fail": ":material/error:"}[verdict["level"]])
    for item in verdict["attention"]:
        st.markdown(f"{STATUS_ICON[item['status']]} **{md_escape(item['check'])}**: {md_escape(item['detail'])}"
                    + (f"  \n:gray[{item['meaning']}]" if item["meaning"] else ""))
    for n in plan.profile.get("notes") or []:
        st.warning(md_escape(n))

    cards = dict(logic.summarize_profile(plan.profile))
    key_facts = ["Cells", "Genes", "Organism", "Protocol", "Batches"]
    cols = st.columns(len(key_facts))
    for col, label in zip(cols, key_facts):
        col.metric(label, cards[label], border=True)
    with st.expander("All measurements", icon=":material/straighten:"):
        rest = [(k, v) for k, v in cards.items() if k not in key_facts]
        for i in range(0, len(rest), 4):
            cols = st.columns(4)
            for col, (label, value) in zip(cols, rest[i:i + 4]):
                col.metric(label, value)

    ctx = diag.context
    for f in ctx.sources_failed:
        st.warning(f"Could not read {md_escape(f['source'])}: {md_escape(f['reason'])}")
    for key, votes in ctx.conflicts().items():
        st.warning(f"Sources disagree on **{md_escape(key)}**: {md_escape(votes)} → using {code_span(ctx.get(key))}")

    st.subheader("Quality control", anchor=False)
    figs = logic.qc_figures(diag, plan)
    cols = st.columns(2)
    for i, (name, fig) in enumerate(figs.items()):
        cols[i % 2].plotly_chart(fig, key=f"qc_{name}")
        cols[i % 2].caption(QC_NOTES.get(name, ""))
    checks = logic.quality_checks(diag.qc)
    with st.expander(f"All {len(checks)} quality checks", icon=":material/fact_check:"):
        for _, row in checks.iterrows():
            st.markdown(f"{STATUS_ICON[row['status']]} **{md_escape(row['check'])}**: {md_escape(row['detail'])}"
                        + (f"  \n:gray[{row['meaning']}]" if row["meaning"] and row["status"] != "pass" else ""))
    with st.expander("Metadata sources", icon=":material/menu_book:"):
        st.caption("Read: " + ", ".join(md_escape(src) for src in ctx.sources_read))
        st.dataframe(logic.facts_table(ctx), hide_index=True)
    footer(back=DATA, forward=(f"Continue: {PIPELINE}", PIPELINE, True))


# -- 3 pipeline ------------------------------------------------------------------------ #
def option_cards(rows: pd.DataFrame) -> None:
    """Every option of a decision as a short block: score, evidence, why it scored so, pros, cons, references."""
    for _, r in rows.iterrows():
        mark = ":green[:material/check_circle:] " if r["chosen"] else ""
        head = f"{mark}**{r['name']}** · score {r['score']:g} · evidence: {r['evidence']}"
        if not r["available"]:
            head += f" · :gray[not available: {md_escape(r['why unavailable'])}]"
        st.markdown(head)
        bits = [f"{label}: {r[col]}" for label, col in (("Why", "reasons"), ("Pros", "pros"), ("Cons", "cons"),
                                                         ("References", "references")) if r[col]]
        if bits:
            st.caption("  \n".join(bits))


def decision_editor(plan, d, user: dict, *, expanded: bool = False) -> None:
    """One decision of the plan: its question and answer, the reasons, and a box to choose another option."""
    res = plan.selection["results"][d.id]
    chosen = plan.choices[d.id]
    flag = "  :orange[unsure]" if res["uncertain"] else ""
    with st.expander(f"{d.question} → **{d.option(chosen).name}**{flag}", expanded=expanded):
        st.write(d.why_critical)
        rows = logic.decision_rows(plan, d.id)
        available = rows.loc[rows["available"], "option"].tolist()
        if chosen not in available:
            available = [chosen] + available
        pick = st.selectbox("Option", available, index=available.index(chosen), key=f"pick_{d.id}",
                            format_func=lambda o: d.option(o).name)
        if pick != chosen:
            user[d.id] = pick
            st.caption(":orange[Not applied yet.] Press “Apply … and rebuild the plan” below the decisions; "
                       "leaving this page first drops the change.")
        option_cards(rows)


def box_value(key: str, value):
    """What the box of a threshold shows for a plan value: 0 where the plan has none (off); all but the
    mitochondrial percentage are counts."""
    return float(value or 0.0) if key == "max_pct_mito_cell" else int(value or 0)


def box_off(dec) -> bool:
    """0 = off in the box of a decision where the plan or the engine has no bound (a 0 bound drops every cell)."""
    engine = dec.auto_value if dec.auto_reason is not None else dec.value
    return dec.value is None or engine is None


def from_box(dec, number):
    """The plan value a number in the box of a decision stands for (the inverse of box_value)."""
    if box_off(dec) and number == 0:
        return None
    return float(number) if dec.key == "max_pct_mito_cell" else int(number)


def page_pipeline() -> None:
    need_data()
    mark_seen(PIPELINE)
    from grnbench.autoprep import plan_preprocessing
    from grnbench.kb import DECISIONS, EVIDENCE_LEVELS, KB_VERSION, STAGES

    plan, diag = S["plan"], S["diag"]
    st.caption(f"Chosen by rules from the knowledge base v{KB_VERSION}, applied to this dataset's profile. "
               "Every choice shows its reasons, evidence level and references.")
    st.info("Scientific goal: **" + (
        "one pooled network over the complete dataset" if plan.goal == "pooled"
        else "a separate network for every eligible cell type")
        + "**. Pipeline alternatives cannot change this goal.")
    if plan.warnings:
        said = [logic.plain_warning(w, escape=True) for w in plan.warnings]
        st.warning(said[0] if len(said) == 1 else "\n".join(f"- {w}" for w in said))
        notes = logic.option_notes(plan)
        if notes:
            st.caption("  \n".join(md_escape(n) for n in notes))

    overview = logic.pipeline_overview(plan)
    unsure = [r for r in overview if r["uncertain"] and r["id"] != "context_scope"]
    st.subheader("At a glance", anchor=False)
    if unsure:
        st.markdown(f":orange[:material/help:] **The engine is unsure about {len(unsure)} of {len(overview)} decisions** "
                    "(below, under *Worth a look*). The others are clear-cut for this data.")
    else:
        st.markdown(f":green[:material/check_circle:] **All {len(overview)} decisions are clear-cut for this data.**")
    glance = pd.DataFrame([{"stage": r["stage"], "decision": r["question"], "chosen": r["choice"],
                            "confidence": "unsure" if r["uncertain"] else "clear", "impact": r["impact"]}
                           for r in overview])
    st.dataframe(glance.style.map(lambda v: "color: #B45309; font-weight: 600" if v == "unsure" else "",
                                  subset=["confidence"]), hide_index=True, height=theme.table_height(len(overview), 560))

    user = {}      # pending = dropdowns that differ from the plan in THIS run; never kept in session_state
    pending_box = st.empty()       # filled once the dropdowns below have been drawn and the pending ones are known
    by_id = {d.id: d for d in DECISIONS}
    if unsure:
        st.subheader("Worth a look", anchor=False)
        st.caption("Close calls: more than one option scored about the same. Read the reasons and change the choice "
                   "if you know something the data cannot tell.")
        for r in unsure:
            decision_editor(plan, by_id[r["id"]], user, expanded=True)
    st.subheader("All decisions", anchor=False)
    with st.expander("Evidence levels", icon=":material/help:"):
        for k, v in EVIDENCE_LEVELS.items():
            st.write(f"**{k}**: {v}")
    for stage in STAGES:
        decisions = [d for d in DECISIONS if d.id != "context_scope" and d.stage == stage.id
                     and d.id in plan.selection["results"]
                     and not plan.selection["results"][d.id]["uncertain"]]
        if not decisions:
            continue
        st.markdown(f"##### {stage.name}")
        for d in decisions:
            decision_editor(plan, d, user)
    if user:
        n = len(user)
        pending_box.warning(
            f"**{n} choice{'s' if n != 1 else ''} changed but not applied yet.** Press “Apply {n} change(s) and "
            "rebuild the plan” at the end of the decisions. If you leave this page first, the change is dropped and "
            "the next steps use the current plan.", icon=":material/pending:")
    if user and st.button(f"Apply {len(user)} change(s) and rebuild the plan", type="primary", icon=":material/refresh:"):
        for k in [k for k in S.keys() if k.startswith("num_")]:     # a number sent with this click: the boxes, drawn
            dec = plan.decisions.get(k.removeprefix("num_"))           # below, have not written it into the plan yet
            if dec is not None and from_box(dec, S[k]) != dec.value:
                plan.set(dec.key, from_box(dec, S[k]), TYPED)
        new_plan = plan_preprocessing(diag, tf_list=S.get("tfs"),
                                      choices={**plan.choices, **user}, goal=plan.goal)
        for key, dec in plan.decisions.items():      # a value typed in a box stays typed
            if dec.reason == TYPED and key in new_plan.decisions:
                new_plan.set(key, dec.value, TYPED)
        S["plan"] = new_plan
        reset_downstream(*PLAN_EDIT_DOWNSTREAM)
        # A box keeps its value through the rebuild (on the server and in the browser) and would write the old plan's
        # value into the new one. Writing the new value before the boxes below are drawn makes both show it.
        for k in [k for k in S.keys() if k.startswith("num_")]:
            dec = new_plan.decisions.get(k.removeprefix("num_"))
            if dec is None:
                del S[k]
            else:
                S[k] = box_value(dec.key, dec.value)
        st.rerun()

    st.subheader("Thresholds and sizes", anchor=False)
    editable = ["min_genes_per_cell", "max_genes_per_cell", "max_counts_per_cell",
                "max_pct_mito_cell", "min_cells_per_gene", "subsample_cells", "cells_per_metacell"]
    shown = [k for k in editable if k in plan.decisions]
    for i in range(0, len(shown), 2):
        cols = st.columns(2)
        for col, key in zip(cols, shown[i:i + 2]):
            dec = plan.decisions[key]
            cur = dec.value
            as_int = key != "max_pct_mito_cell"      # every other threshold is a count
            new = col.number_input(dec.label, value=box_value(key, cur),
                                   step=1 if as_int else 0.5, key=f"num_{key}", help="0 = off" if box_off(dec) else None)
            new_v = from_box(dec, new)
            if new_v != cur:
                plan.set(key, new_v, TYPED)
                reset_downstream(*PLAN_EDIT_DOWNSTREAM)
            col.caption(logic.decision_caption(dec, plan))      # after set: an edit shows what the engine chose at once
    st.markdown("**Cellular contexts:** " + ", ".join(code_span(c["name"]) for c in plan.contexts))

    with st.expander("Reproduce from a terminal", icon=":material/terminal:"):
        records = S.get("records")
        if records:
            st.caption("Exact commands from the completed cleaning run.")
            show_commands([record["cli"] for record in records])
        else:
            st.info("The exact commands appear after Run cleaning, when the selected regulator list has been "
                    "materialised as tf_list.txt. Before that point, printing a command could silently omit "
                    "the knowledge-base regulator choice.")
        import json
        st.download_button("Download plan.json", json.dumps(plan.to_dict(), indent=2, default=str),
                           file_name="plan.json", icon=":material/download:")
    if user:        # the buttons below are where the change used to be lost without a word
        st.caption(f":orange[Continuing now drops the {len(user)} changed choice{'s' if len(user) != 1 else ''} "
                   "above.] Press “Apply” first to keep them.")
    footer(back=PROFILE, forward=(f"Continue: {CLEAN}", CLEAN, True), alt=("Compare pipelines first (optional)", COMPARE))


def warn_if_contexts_left_out(screen) -> None:
    """Say when the winning pipeline cleans fewer cell types than the recommended one (see logic.screening_scope)."""
    scope = logic.screening_scope(screen)
    if scope["left_out"]:
        st.warning(f"**{md_escape(scope['best'])}** keeps only {', '.join(md_escape(k) for k in scope['kept'])}; it "
                   f"leaves out {', '.join(md_escape(k) for k in scope['left_out'])}. The engine scores each candidate on the mean of its own contexts, "
                   "so a candidate that drops hard cell types can score higher without being better on the same "
                   "cells. Compare it with the others on the context they share before adopting it.")


def screening_error_message(screen) -> str:
    """One user-facing reason when screening produced no eligible finite winner."""
    rows = screen.get("rows")
    errors = []
    if rows is not None and "error" in rows:
        errors = sorted({str(value) for value in rows["error"].dropna() if str(value).strip()})
    detail = " ".join(errors)
    return "No pipeline could be compared for this goal." + (f" {md_escape(detail)}" if detail else "")


# -- 4 compare pipelines ----------------------------------------------------------------- #
METRIC_NOTES = {
    "reference_auprc_ratio": ("Recovery of the reference", "How well the pipeline's network recovers the selection half of "
                              "the reference network (1 = random). Higher is better."),
    "edge_stability": ("Edge stability", "Share of the strongest links found again in an independent half of the cells. "
                       "Higher is better."),
    "depth_leakage": ("Depth leakage", "How strongly the most variable genes still follow sequencing depth. Lower is better."),
    "batch_leakage": ("Batch leakage", "How well the batches can still be told apart after cleaning (0 = fully mixed). "
                      "Lower is better."),
    "n_cells": ("Cells kept", "Cells that survive cleaning. More is better, unless the extra cells are poor."),
}


def page_compare() -> None:
    need_data()
    from grnbench.kb import DECISIONS
    from grnbench.screen import screen_candidates
    from grnbench.selector import select
    from grnbench.profile import Profile

    plan = S["plan"]
    selection = select(Profile(**plan.profile))
    rec = selection.chosen()
    differs = [f"{k} = {v}" for k, v in plan.choices.items()
               if k != "context_scope" and v != rec.get(k)]
    differs += [f"{d.label} = {d.value}" for d in plan.decisions.values()
                if d.reason == TYPED]
    if differs:
        st.warning("The current plan differs from the engine's recommendation (" + "; ".join(differs) + "). "
                   "The candidates below start from the recommendation, not from the current plan, so none of "
                   "them has these differences, and 'Use this pipeline' replaces the current plan with the one "
                   "you pick. To keep the current plan, do not adopt a candidate.")
    auto = selection.candidates(max_candidates=4, goal=plan.goal)     # exactly what screen_candidates runs
    extra = S.setdefault("extra_candidates", [])
    with st.container(border=True, key="card-candidates"):
        st.markdown(style.card_title_html(1, "What will be compared", "Each candidate is cleaned and measured on your data."),
                    unsafe_allow_html=True)
        st.markdown("Automatic alternatives (uncertain decisions within the fixed scientific goal): "
                    + (", ".join(code_span(c["name"]) for c in auto[1:]) or "none - every decision was clear-cut") +
                    ". The fixed `baseline` pipeline is always screened too; without a reference network it is "
                    "the default choice.")
        with st.expander("Add your own alternative", icon=":material/add_circle:"):
            c1, c2, c3 = st.columns([2, 2, 1], vertical_alignment="bottom")
            dec = c1.selectbox("Decision", [d.id for d in DECISIONS if d.id != "context_scope"])
            point = next(d for d in DECISIONS if d.id == dec)
            opts = [o.id for o in point.options if point.availability(o.id)[0]]
            opt = c2.selectbox("Option", opts)
            if c3.button("Add", width="stretch"):
                name = f"{dec}={opt}"
                if opt == rec.get(dec):
                    st.warning(f"`{name}` is already the recommended pipeline's choice: nothing to compare.")
                elif name in {c["name"] for c in auto + extra}:
                    st.warning(f"`{name}` is already in the comparison.")
                else:
                    extra.append({"name": name, "choices": {dec: opt}})
        if extra:
            st.markdown("Custom: " + ", ".join(code_span(e["name"]) for e in extra))
            if st.button("Clear custom alternatives"):
                extra.clear()
                st.rerun()

    if st.button("Run and compare", type="primary", icon=":material/compare_arrows:"):
        S.pop("screen", None)
        with st.spinner("Running every candidate pipeline: about a minute for a small dataset, longer for a large one..."):
            with guarded("compare the pipelines"):
                S["screen"] = screen_candidates(
                    S["diag"], S["data_path"], logic.fresh_folder(Path(S["workdir"]) / "screening"),
                    tf_list=S.get("tfs"), reference_pairs=S.get("reference"),
                    reference_pairs_by_context=S.get("reference_by_context"),
                    selection=selection, extra=list(extra),
                    gene_mapping_path=S.get("gene_mapping_path"), goal=plan.goal)
    res = S.get("screen")
    if res is None:
        footer(back=PIPELINE, forward=(f"Skip: {CLEAN}", CLEAN, False))
        return
    if res.get("best") is None:
        st.error(screening_error_message(res))
        footer(back=PIPELINE, forward=(f"Continue: {CLEAN}", CLEAN, True))
        return
    import plotly.express as px
    rows = res["rows"]
    st.subheader("Results", anchor=False)
    st.success(f"Best: **{md_escape(res['best'])}** - rule: {md_escape(res['rule'])}", icon=":material/check_circle:")
    warn_if_contexts_left_out(res)
    ranking = res["ranking"].round(3)
    sizes = {c: st.column_config.NumberColumn(c, format="%.0f", help="Averaged over the contexts of the candidate.")
             for c in ("n_cells", "n_genes", "n_tfs") if c in ranking}
    st.dataframe(ranking, column_config=sizes)
    metrics = [m for m in METRIC_NOTES if m in rows and rows[m].notna().any()]
    if metrics:
        tabs = st.tabs([METRIC_NOTES[m][0] for m in metrics])
        for tab, m in zip(tabs, metrics):
            with tab:
                st.caption(METRIC_NOTES[m][1])
                st.plotly_chart(px.bar(rows, x="candidate", y=m, color="context", barmode="group", height=330),
                                key=f"scr_{m}")
    st.subheader("Pros and cons against the recommended pipeline", anchor=False)
    pc = [{"candidate": n, "better": "; ".join(v["pros"]) or "-", "worse": "; ".join(v["cons"]) or "-"}
          for n, v in res["pros_cons"].items() if n != "recommended"]
    if pc:
        st.dataframe(pd.DataFrame(pc), hide_index=True)
    with st.container(border=True, key="card-adopt"):
        st.markdown(style.card_title_html(2, "Choose the pipeline for cleaning"), unsafe_allow_html=True)
        st.caption("Nothing changes until you press Use this pipeline. Continue keeps the pipeline you have now.")
        c1, c2 = st.columns([3, 1], vertical_alignment="bottom")
        adopt = c1.selectbox("Pipeline to use for cleaning", list(res["plans"]),
                             index=list(res["plans"]).index(res["best"]) if res["best"] in res["plans"] else 0)
        if c2.button("Use this pipeline", type="primary", width="stretch"):
            S["plan"] = res["plans"][adopt]
            S["user_choices"] = {}   # step 3's edits and pending picks belonged to the plan just replaced
            reset_downstream("records", "resolved_tfs", "resolved_tf_provenance", "selected_tf_snapshot",
                             "runs", "bench")
            from grnbench.autoprep import resolved_tf_snapshot
            names, provenance = resolved_tf_snapshot(res["records"][adopt])
            S["selected_tf_snapshot"] = {"names": names, "provenance": provenance}
            S["screen_reference"] = res.get("reference") or None      # the plan was chosen on this split
            st.success(f"Pipeline '{md_escape(adopt)}' adopted - go to 5 · Clean."
                       + (" It replaced the previous plan." if differs else ""))
    footer(back=PIPELINE, forward=(f"Continue: {CLEAN}", CLEAN, True))


# -- 5 clean --------------------------------------------------------------------------- #
def page_clean() -> None:
    need_data()
    from grnbench.autoprep import DEFAULT_SEED, execute_plan, resolved_tf_snapshot

    plan = S["plan"]
    with st.container(border=True, key="card-clean"):
        st.markdown(f"**Strategy:** {code_span(plan.value('strategy'))} · **Contexts:** "
                    + ", ".join(code_span(c["name"]) for c in plan.contexts))
        st.caption("A context is the set of cells one network is built from. Each one is cleaned separately.")
        if st.button("Run cleaning", type="primary", icon=":material/cleaning_services:"):
            with st.spinner("Cleaning..."):
                snapshot = S.get("selected_tf_snapshot")
                S["records"] = execute_plan(plan, S["data_path"], logic.fresh_folder(Path(S["workdir"]) / "clean"),
                                            tf_list=snapshot["names"] if snapshot else S.get("tfs"),
                                            tf_provenance=snapshot["provenance"] if snapshot else None,
                                            gene_mapping_path=S.get("gene_mapping_path"),
                                            seed=DEFAULT_SEED)    # the seed step 3 shows
                S["resolved_tfs"], S["resolved_tf_provenance"] = resolved_tf_snapshot(S["records"])
            reset_downstream("runs", "bench", "bench_on")
    recs = S.get("records")
    if not recs:
        force_gate_card(plan, recs)
        footer(back=PIPELINE)
        return
    tbl = logic.retention_table(recs)
    st.subheader("What the cleaning did", anchor=False)
    for r in recs:
        rows = tbl[(tbl["context"] == r["context"]) & (tbl["step"] != "FAILED")]
        if r["error"] or rows.empty:
            st.error(f"{md_escape(r['context'])}: {md_escape(r['error'])}")
            continue
        c = st.columns([1.4, 1, 1, 1])
        c[0].markdown(f"**{md_escape(r['context'])}**")
        c[1].metric("Cells kept", f"{rows['cells'].iloc[-1]:,.0f}", f"of {rows['cells'].iloc[0]:,.0f}", delta_color="off",
                    delta_arrow="off", border=True)
        c[2].metric("Genes kept", f"{rows['genes'].iloc[-1]:,.0f}", f"of {rows['genes'].iloc[0]:,.0f}", delta_color="off",
                    delta_arrow="off", border=True)
        c[3].metric("Share of cells kept", f"{rows['cells'].iloc[-1] / max(rows['cells'].iloc[0], 1):.0%}", border=True)
    force_gate_card(plan, recs)
    warn_if_forced()
    with st.expander("Cells and genes removed at each step", icon=":material/format_list_numbered:"):
        st.dataframe(tbl, hide_index=True)
    with st.expander("Exact commands", icon=":material/terminal:"):
        show_commands([r["cli"] for r in recs])
    footer(back=PIPELINE, forward=(f"Continue: {MODELS}", MODELS, True), alt=("Look at the cleaned data", EXPLORE_DATA))


# -- 6 models --------------------------------------------------------------------------- #
def page_models() -> None:
    need_cleaned()

    plan = S["plan"]
    cleaned = any(r.get("processed") for r in S["records"])
    if not cleaned:
        st.warning(f"There is no cleaned data to run the models on: the cleaning was refused. Go back to {CLEAN}, "
                   "fix the cleaning (or tick “Proceed past the failed QC gate(s) anyway” there) and run it again.",
                   icon=":material/block:")
    warn_if_forced()
    with st.container(border=True, key="card-models"):
        st.markdown(style.card_title_html(None, "Choose the models", "Every model gets exactly the same cleaned data."),
                    unsafe_allow_html=True)
        recommended = [m["name"] for m in plan.methods if m.get("recommended")]
        methods = model_picker("models", recommended, all_regulators=S.get("resolved_tfs") is None)
    with st.expander("Add your own model", icon=":material/extension:"):
        st.caption("A .py file with a class exposing `infer(adata, tf_list, **params)` (or a function "
                   "`f(adata, tf_list)`) returning columns source, target, weight. It gets exactly the "
                   "same cleaned data as the built-in models.")
        c1, c2, c3 = st.columns([2, 1, 1], vertical_alignment="bottom")
        up = c1.file_uploader("Model file", type=["py"])
        attr = c2.text_input("Class or function name")
        if c3.button("Register", disabled=not (up and attr)):
            path = save_upload(up, Path(S["workdir"]) / "user_models")
            try:
                reg = logic.register_user_model(path, attr)
                S.setdefault("user_methods", set()).update(r["name"] for r in reg)
                st.success("Registered: " + ", ".join(md_escape(r["name"]) for r in reg))
            except Exception as exc:  # noqa: BLE001
                st.error(f"Could not register the model: {err_text(exc)}")
    if st.button("Run models", type="primary", disabled=not (methods and cleaned), icon=":material/play_arrow:"):
        with st.status("Running the models...", expanded=True) as status:
            bar = st.progress(0.0)
            S["runs"] = logic.run_models(S["records"], methods, logic.fresh_folder(Path(S["workdir"]) / "models"),
                                         tf_list=S.get("resolved_tfs"), strategy=plan.value("strategy"),
                                         progress=lambda f, msg: bar.progress(f, text=md_escape(msg)))
            status.update(label="Models finished", state="complete", expanded=False)
        reset_downstream("bench")
    runs = S.get("runs")
    if runs is not None:
        st.subheader("Results", anchor=False)
        for _, row in (runs[runs["edges"].isna()].iterrows() if "edges" in runs else []):
            st.warning(f"{md_escape(row['method'])} did not finish on {md_escape(row['context'])}: "
                       f"{md_escape(row['error'])}")
        st.dataframe(logic.runs_view(runs), hide_index=True, column_config={
            "n_edges": st.column_config.NumberColumn("links", help="Regulator -> gene links the model returned.", format="%d"),
            "seconds": st.column_config.NumberColumn("seconds", format="%.1f")})
    footer(back=CLEAN, forward=(f"Continue: {BENCHMARK}", BENCHMARK, runs is not None),
           alt=("Explore the networks", EXPLORE_RESULTS) if runs is not None else None, blocked=not cleaned)


# -- 7 benchmark ------------------------------------------------------------------------- #
def _no_edges(runs) -> bool:
    return "edges" not in runs or not runs["edges"].notna().any()


def page_benchmark() -> None:
    need_models()
    warn_if_forced()
    per_context = S["plan"].goal == "per_cell_type"
    with st.container(border=True, key="card-reference"):
        st.markdown(style.card_title_html(None, "Reference network", "Known regulator -> target links the models are scored against."),
                    unsafe_allow_html=True)
        up = st.file_uploader("Or score against another reference network", type=["tsv", "csv", "txt", "gz"])
        if per_context:
            split = (scoring_screen() or {}).get("reference") or {}
            ref_by_context = split.get("evaluation_by_context") or S.get("reference_by_context")
            if up:
                ref_by_context = read_upload(
                    "a context-specific reference (context, source and target columns)",
                    logic.read_pairs_by_context, save_upload(up, Path(S["workdir"]) / "inputs"))
            ref, which, warn = None, "context-specific truth", None
        else:
            ref_by_context = None
            ref, which, warn = logic.reference_for_scoring(
                scoring_screen(), S.get("reference"),
                read_upload("a reference network (a source and a target column)", logic.read_pairs, save_upload(up, Path(S["workdir"]) / "inputs")) if up else None, up.name if up else "")
        if warn:
            st.warning(md_escape(warn))
        if not ref and not ref_by_context:
            needed = ("a table with context, source and target columns" if per_context
                      else "a pooled source/target table")
            st.info(f"No compatible reference yet: load {needed} in step 1 or upload it above.", icon=":material/info:")
            footer(back=MODELS, forward=("Look at the networks instead", EXPLORE_RESULTS, False))
            raise PageDone
        n_ref = sum(map(len, ref_by_context.values())) if ref_by_context else len(ref)
        st.markdown(f"**Reference:** {md_escape(which)} · {n_ref:,} links")
    if st.button("Score models", type="primary", icon=":material/leaderboard:"):
        S.pop("bench", None)
        with guarded("score the models"):
            S["bench"] = logic.benchmark(S["runs"], ref, tf_list=S.get("resolved_tfs"),
                                         reference_pairs_by_context=ref_by_context)
            S["bench_on"] = f"{which} · {n_ref:,} links"
    bench = S.get("bench")
    if bench is not None and bench.empty:
        st.warning("No model produced edges on any context, so there is nothing to score." if _no_edges(S["runs"])
                   else "None of the model results could be scored against this reference.")
    if bench is None or bench.empty:
        footer(back=MODELS)
        return
    user = S.get("user_methods", set())
    bench = bench.assign(kind=["your model" if m in user else "built-in" for m in bench["method"]])
    summ = logic.run_summary(S["records"], S["runs"], bench)
    if summ["top"]:
        st.metric("Highest AUPRC ratio here", f"{summ['top']['method']}", f"{summ['top']['ratio']:.1f}x random", delta_color="off",
                  delta_arrow="off", border=True, help="The highest AUPRC ratio on this dataset. One dataset is not a ranking of the models.")
    metric = st.radio("Show", ["AUPRC ratio", "EPR", "AUROC"], horizontal=True, key="bench_metric")
    st.plotly_chart(logic.score_figure(bench, metric), key=f"bench_{metric}")
    show_score_table(bench)
    c1, c2, _ = st.columns([1, 1.2, 2])
    c1.download_button("Download scores (CSV)", logic.csv_text(bench), file_name="benchmark.csv",
                       icon=":material/download:", width="stretch")
    c2.download_button("Download the whole run (zip)", logic.zip_folder(S["workdir"]),
                       file_name=f"{Path(S['workdir']).name}.zip", icon=":material/folder_zip:", width="stretch")
    footer(back=MODELS, forward=("Explore the networks", EXPLORE_RESULTS, True))


# -- shared result widgets ------------------------------------------------------------------- #
SCORE_HELP = {
    "AUPRC ratio": "Area under the precision-recall curve divided by what a random ranking gets. 1 = random.",
    "EPR": "Early precision ratio: share of true links among the top k predictions (k = number of reference links "
           "found), divided by the random value. 1 = random.",
    "AUROC": "Area under the ROC curve. 0.5 = random, 1 = perfect.",
    "AUPRC": "Area under the precision-recall curve (raw, before dividing by the random level).",
}


def show_score_table(bench) -> None:
    """The numbers behind the chart, with a tooltip on every score column and how to read them."""
    st.dataframe(bench.sort_values("AUPRC ratio", ascending=False), hide_index=True,
                 column_order=[c for c in ["method", "context", "AUPRC ratio", "EPR", "AUROC", "AUPRC",
                                           "reference edges in universe"] if c in bench],
                 column_config={col: st.column_config.NumberColumn(col, help=SCORE_HELP[col],
                                                                   format="%.3f" if col in ("AUPRC", "AUROC") else "%.1f")
                                for col in SCORE_HELP if col in bench})
    with st.expander("Score definitions", icon=":material/help:"):
        for name, text in SCORE_HELP.items():
            st.markdown(f"**{name}**: {text}")
        st.markdown("Contexts from one dataset are not independent replicates: these numbers describe this dataset. "
                    "They are not a ranking of the models; a claim across datasets needs `grnbench compare` over "
                    "independent datasets.")


def show_scores(bench, key: str) -> None:
    """Models ordered by score with the random level marked, then the numbers."""
    st.caption("AUPRC ratio: how many times better than a random ranking a model puts true links first (1 = random). "
               "Higher is better." + (f" Scored on: {md_escape(S['bench_on'])}." if S.get("bench_on") else ""))
    st.plotly_chart(logic.score_figure(bench), key=f"{key}_scores")
    show_score_table(bench)


def show_run_results() -> None:
    """What a quick run produced: headline numbers, scores, cleaning and model tables, where to go next."""
    summ = logic.run_summary(S["records"], S["runs"], S.get("bench"))
    st.subheader("Results", anchor=False)
    failed = [r for r in S["records"] if r["error"]]
    for r in failed:
        st.error(f"Cleaning failed for {md_escape(r['context'])}: {md_escape(r['error'])}")
    warn_if_forced()
    dataset = logic.dataset_label(S.get("data_path"), S.get("demo_paths"))
    scored = S.get("bench") is not None and not S["bench"].empty
    st.success(f"Analysis complete on {md_escape(dataset)}." + ("" if scored else
               " Models not scored: see the warning under Scores." if S.get("reference_warning") else
               " Models not scored: no reference network."), icon=":material/task_alt:")
    if S.get("screen") and S["screen"].get("best") is not None:
        st.info(f"Cleaning pipeline chosen by the engine: **{md_escape(S['screen']['best'])}** (contexts: "
                + ", ".join(md_escape(c["name"]) for c in S["plan"].contexts) + ").", icon=":material/tune:")
        warn_if_contexts_left_out(S["screen"])
    elif S.get("screen"):
        st.error(screening_error_message(S["screen"]))
    c = st.columns(4)
    c[0].metric("Cells used", f"{summ['cells_used']:,}", f"of {summ['cells_loaded']:,} loaded" if summ["cells_loaded"] else None,
                delta_color="off", delta_arrow="off", border=True,
                help="Cells left after quality control: empty droplets, damaged cells and doublets are removed.")
    c[1].metric("Genes", f"{summ['genes_used']:,}", border=True)
    c[2].metric("Models run", f"{summ['models_ok']} of {summ['models_total']}", border=True)
    top = summ["top"]
    c[3].metric("Highest AUPRC ratio here", f"{top['method']}" if top else "not scored", border=True,
                delta=f"{top['ratio']:.1f}x random" if top else None, delta_color="off", delta_arrow="off",
                help="The highest AUPRC ratio on this dataset. One dataset is not a ranking of the models."
                if top else "Give a reference network to score the models.")
    for _, row in S["runs"][S["runs"]["edges"].isna()].iterrows() if "edges" in S["runs"] else []:
        st.warning(f"{md_escape(row['method'])} did not finish on {md_escape(row['context'])}: "
                   f"{md_escape(row['error'])}")
    bench = S.get("bench")
    t_scores, t_clean, t_models = st.tabs(["Scores", "Cleaning", "Models"])
    with t_scores:
        if S.get("reference_warning"):
            st.warning(md_escape(S["reference_warning"]))
        if bench is not None and not bench.empty:
            show_scores(bench, "quick")
        elif not S.get("reference_warning"):
            st.info("No reference network, so the models were run but not scored. Look at their links in "
                    "Explore results, or add a reference in step 7.", icon=":material/info:")
    with t_clean:
        st.dataframe(logic.retention_table(S["records"]), hide_index=True)
    with t_models:
        st.dataframe(logic.runs_view(S["runs"]), hide_index=True)
    n1, n2, n3, _ = st.columns([1.3, 1.3, 1.3, 1])
    n1.button("Explore the networks", on_click=goto, args=(EXPLORE_RESULTS,), type="primary",
              icon=":material/share:", width="stretch", key="next-results")
    n2.button("Explore your data", on_click=goto, args=(EXPLORE_DATA,), icon=":material/scatter_plot:",
              width="stretch", key="next-data")
    n3.button("Step-by-step workflow", on_click=goto, args=(PROFILE,), icon=":material/route:",
              width="stretch", key="next-flow", help="Review the profile, the pipeline and every setting.")
    with st.expander("Where are my files?", icon=":material/folder_open:"):
        st.code(str(S["workdir"]), language=None)
        st.download_button("Download the whole run (zip)", logic.zip_folder(S["workdir"]),
                           file_name=f"{Path(S['workdir']).name}.zip", icon=":material/download:")


# -- 0 quick run ------------------------------------------------------------------------- #
def page_quick() -> None:
    done = bool(S.get("quick_done")) and S.get("runs") is not None
    if done:
        show_run_results()
        st.markdown('<div class="gb-foot"></div>', unsafe_allow_html=True)
    # after a run the form folds away: the results are what the person came for
    form = (st.expander("Change inputs and run again", icon=":material/replay:")
            if done else st.container())
    with form:
        quick_form()


def quick_form() -> None:
    """Inputs on the left; on the right a run panel that sums up what will run and holds the Run button, so the
    primary action is on screen without scrolling. On a narrow screen the columns stack: the panel comes last."""
    inputs, side = st.columns([1.75, 1], gap="large")
    with inputs:
        with st.container(border=True, key="card-data"):
            st.markdown(style.card_title_html(1, "Input counts", "The demo dataset, an uploaded file, or a path on "
                                              "this machine."), unsafe_allow_html=True)
            data_path, tf_path, gold_path = pick_dataset("quick")
            goal = st.radio(
                "Network goal", ["pooled", "per_cell_type"], horizontal=True,
                format_func=lambda value: (
                    "One pooled network (all cells)" if value == "pooled"
                    else "One network per eligible cell type"),
                key="quick_goal")
            lock, lock_problem = mixed_lock("quick")
        with st.container(border=True, key="card-regulators"):
            st.markdown(style.card_title_html(2, "Regulators and reference network", "Both optional."),
                        unsafe_allow_html=True)
            c1, c2 = st.columns(2)
            tf_up = c1.file_uploader(
                "TF list", type=["txt", "tsv", "csv"], key="quick_tf",
                help="The genes allowed to act as regulators: one gene symbol per line (.txt), or a .csv/.tsv with a "
                     "symbol column. Without a file, GRNBench uses its curated regulators for human or mouse data, "
                     "and every gene only when no curated source applies.")
            ref_up = c2.file_uploader(
                "Reference network", type=["tsv", "csv", "txt", "gz"], key="quick_ref",
                help="Known regulator -> target links, in two columns named source and target. Needed to score "
                     "the models.")
            if tf_path is not None:
                st.caption("The demo brings both; a file uploaded here replaces the demo's.")
        no_tfs = tf_path is None and tf_up is None
        with st.container(border=True, key="card-models"):
            st.markdown(style.card_title_html(3, "Models", "Start from a preset, or choose models individually."),
                        unsafe_allow_html=True)
            if no_tfs and data_path is not None:
                st.info("No TF list: human and mouse data use the curated regulator collection; otherwise every "
                        "gene is a candidate regulator and some models are much slower. Gene identifiers must match "
                        "the collection, or the run stops instead of silently broadening the network.")
            methods = model_picker("quick", all_regulators=no_tfs)
        with st.expander("Advanced options", icon=":material/settings_suggest:"):
            screen = st.checkbox("Let the engine compare candidate cleaning pipelines first (slower)",
                                 key="quick_screen", help="It only changes the choice when you give a reference network.")
            mapping_up = st.file_uploader(
                "Ensembl ID to gene-symbol mapping", type=["tsv", "csv", "txt"], key="quick_gene_mapping",
                help="Two columns: input gene ID and gene symbol. The file is fingerprinted in the run provenance.")
    with side, st.container(border=True, key="run-panel"):
        quick_run_panel(data_path, tf_path, gold_path, tf_up, ref_up, mapping_up, goal, lock, lock_problem,
                        methods, screen)


def quick_run_panel(data_path, tf_path, gold_path, tf_up, ref_up, mapping_up, goal, lock, lock_problem,
                    methods, screen) -> None:
    """What the quick run will do, what is still missing, and the Run button; the run's progress shows here too."""
    ready = data_path is not None and bool(methods) and lock_problem is None
    demo_chosen = S.get("quick_source", "Demo dataset") == "Demo dataset"
    data = (("Demo dataset" if demo_chosen else Path(str(data_path)).name) if data_path is not None else
            ("Demo, not created yet" if demo_chosen else "not chosen"))
    summary = [
        ("Data", data),
        ("Goal", "One pooled network" if goal == "pooled" else "One network per cell type"),
        ("Regulators", "Uploaded TF list" if tf_up else ("Demo TF list" if tf_path else "Knowledge base")),
        ("Reference", ref_up.name if ref_up else ("Demo reference" if gold_path else "None: models not scored")),
        ("Models", (", ".join(methods) if len(methods) <= 4 else f"{len(methods)} selected") if methods else "none"),
        ("Pipeline", "Compared first" if screen else "Default"),
    ]
    st.markdown(style.card_title_html(None, "Run") + style.summary_html(summary), unsafe_allow_html=True)
    missing = ("Press Create the demo dataset in card 1." if not data_path and demo_chosen else
               "Choose a dataset in card 1." if not data_path else
               "Choose at least one model in card 3." if not methods else
               f"The mixed-species override needs both parts: {lock_problem}" if lock_problem else None)
    if missing:
        st.caption(missing)
    if st.button("Run", type="primary", disabled=not ready, key="quick_run", icon=":material/play_arrow:",
                 width="stretch"):
        from grnbench.tfs import load_tf_list
        inputs = Path(base) / "uploads"
        if tf_up:
            tf_path = save_upload(tf_up, inputs)
        if ref_up:
            gold_path = save_upload(ref_up, inputs)
        gene_mapping_path = (
            save_upload(mapping_up, inputs) if mapping_up else None)
        tfs = read_upload("a TF list (one gene symbol per line)", load_tf_list, tf_path) if tf_path else None
        reference = (read_upload("a reference network (a source and a target column)", logic.read_pairs, gold_path)
                     if gold_path and goal == "pooled" else None)
        reference_by_context = (read_upload(
            "a context-specific reference (context, source and target columns)",
            logic.read_pairs_by_context, gold_path)
            if gold_path and goal == "per_cell_type" else None)
        with st.status("Running the analysis...", expanded=True) as status:
            bar = st.progress(0.0)
            try:
                out = logic.quick_run(data_path, base, methods, tf_list=tfs, reference=reference, screen=screen,
                                      goal=goal,
                                      reference_by_context=reference_by_context,
                                      orientation=S.get("quick_orientation", "auto"),
                                      gene_mapping_path=gene_mapping_path,
                                      progress=lambda f, msg: bar.progress(f, text=md_escape(msg)), **lock)
            except Exception as exc:  # noqa: BLE001 - say what stopped it, not a stack trace
                status.update(label="The run stopped", state="error", expanded=True)
                st.error(f"The run stopped: {err_text(exc)}")
                shell = logic.default_shell()
                for argv in getattr(exc, "commands", ()):        # logic.CleaningRefused: the same command with --force
                    try:
                        st.code(logic.shell_command(argv, shell), language=logic.SHELL_LANGUAGE[shell])
                    except logic.ShellQuoteError as quote:
                        st.warning(md_escape(quote))
                raise PageDone from None
            status.update(label="Analysis complete", state="complete", expanded=False)
        reset_downstream(*DOWNSTREAM)
        S.update(workdir=out["workdir"], data_path=str(data_path), tfs=tfs,
                 resolved_tfs=out["tf_list"], resolved_tf_provenance=out["tf_provenance"],
                 reference=reference,
                 reference_by_context=reference_by_context,
                 gene_mapping_path=(str(gene_mapping_path) if gene_mapping_path else None),
                 diag=out["diag"], plan=out["plan"], user_choices={}, records=out["records"], runs=out["runs"],
                 reference_warning=out["reference_warning"])
        if out["bench"] is not None and not out["bench"].empty:
            S["bench"] = out["bench"]
            S["bench_on"] = out["scored_on"]
        if out["screen"] is not None:
            S["screen"] = out["screen"]
            S["screen_reference"] = out["screen"].get("reference") or None
        S["quick_done"] = True
        st.rerun()          # draw the results above the (now folded) form


# -- 8 explore data ---------------------------------------------------------------------- #
def stage_data(stage: str):
    return cached("stage", (str(S.get("workdir")), stage), lambda: logic.load_stage(S["diag"], S.get("records"), stage))


def embedding_cached(stage: str, method: str, max_cells: int):
    return cached("embed", (str(S.get("workdir")), stage, method, max_cells),
                  lambda: logic.embedding_frame(stage_data(stage), method, max_cells=max_cells),
                  what=f"Computing the {method} map" + (" (UMAP takes 20-30 s the first time after the app starts)"
                                                       if method == "UMAP" else "") + "...")


def page_explore_data() -> None:
    need_data()
    st.caption("Exploration of this dataset, not a result: nothing here is a registered experiment or a claim.")
    stages = logic.stage_choices(S.get("records"))
    stage = st.radio("Look at", stages, horizontal=True, key="explore_stage", index=min(1, len(stages) - 1),
                     format_func=md_escape)
    adata = stage_data(stage)
    c = st.columns(4)
    c[0].metric("Cells", f"{adata.n_obs:,}", border=True)
    c[1].metric("Genes", f"{adata.n_vars:,}", border=True)
    detection, _ = logic.gene_detection(adata)
    c[2].metric("Zeros", "n/a" if np.isnan(detection).all() else logic.percent_text(1 - np.nanmean(detection)), border=True,
                help="share of count entries that are zero; n/a when only a centred or scaled matrix is left")
    tfs = S.get("resolved_tfs", S.get("tfs"))
    if tfs:
        c[3].metric("TFs present", f"{len({str(g).upper() for g in adata.var_names} & {t.upper() for t in tfs})}/{len(tfs)}",
                    border=True)
    if len(stages) == 1:
        st.info("This is the data as loaded. Clean it to compare before and after.", icon=":material/info:")
        st.button("Clean the data", on_click=goto, args=(CLEAN,), key="explore-clean", icon=":material/cleaning_services:")

    tab_map, tab_genes, tab_obs = st.tabs(["Map of the cells", "Genes and TFs", "Cell annotations"])
    with tab_map:
        st.caption("Each dot is a cell; cells with similar expression sit close together. Colour them by any "
                   "annotation to see whether the groups stay apart.")
        c1, c2, c3 = st.columns([1, 1, 2])
        method = c1.radio("Map", ["PCA", "UMAP"], horizontal=True, key="explore_method",
                          help="PCA is instant; UMAP takes longer and needs umap-learn")
        max_cells = c2.select_slider("Cells drawn", [1000, 2000, 3000, 5000], value=3000, key="explore_n")
        try:
            frame = embedding_cached(stage, method, max_cells)
        except Exception as exc:  # noqa: BLE001
            st.error(f"Could not draw the map: {err_text(exc)}")
            frame = None
        if frame is not None:
            options = logic.color_choices(frame)
            color = c3.selectbox("Colour by", options or [None], key="explore_color")
            if frame.attrs["n_cells_total"] > len(frame):
                st.caption(f"{len(frame):,} of {frame.attrs['n_cells_total']:,} cells drawn (random sample).")
            if len(stages) > 1 and stage != stages[0]:
                try:
                    raw = embedding_cached(stages[0], method, max_cells)
                except Exception as exc:  # noqa: BLE001
                    st.warning(f"Could not draw the raw map: {err_text(exc)}")
                    raw = None
                left, right = st.columns(2)
                if raw is not None:
                    left.plotly_chart(logic.embedding_figure(raw, color if color in raw else None,
                                                             title=f"Before: {stages[0]}"),
                                      key="explore_map_raw")
                right.plotly_chart(logic.embedding_figure(frame, color, title=f"After: {stage}"),
                                   key="explore_map")
                st.caption("Two separate maps: each is drawn from its own random sample of cells and has its own "
                           "axes, so a dot on one is not the same cell or place on the other. Compare their shapes: "
                           "damaged cells and empty droplets that stretch the raw map should be gone, and real groups "
                           "should stay apart.")
            else:
                st.plotly_chart(logic.embedding_figure(frame, color, title=f"{stage}: {method}"),
                                key="explore_map")
    with tab_genes:
        tf_key = None if tfs is None else tuple(sorted({str(t).upper() for t in tfs}))
        summary = cached("summary", (str(S.get("workdir")), stage, tf_key),
                         lambda: logic.gene_summary(adata, tfs), what="Summarising the genes...")
        source = summary.attrs.get("detection_source", "")
        if summary["detection"].isna().all():
            st.warning(f"Detection cannot be shown for this stage: {md_escape(source)}.")
        c1, c2 = st.columns([2, 1])
        query = c1.text_input("Find a gene", key="explore_find")
        only_tf = c2.checkbox("Only TFs", value=False, disabled="TF" not in summary, key="explore_only_tf")
        view = summary
        if query:
            view = view[view["gene"].str.upper().str.contains(query.strip().upper(), regex=False)]
        if only_tf and "TF" in view:
            view = view[view["TF"]]
        st.dataframe(view.head(500).round(4), hide_index=True)
        st.caption(f"detection = fraction of cells with a count above zero (read from the {md_escape(source)}); mean and "
                   "variance are of the normalised expression. Showing up to 500 rows.")
        default_genes = (view.loc[view["TF"], "gene"].head(3).tolist() if "TF" in view and view["TF"].any()
                         else view["gene"].head(3).tolist())
        genes = st.multiselect("Plot the expression of", summary["gene"].tolist(), default=default_genes,
                               max_selections=6, key=f"explore_genes_{stage}")
        group_opts = [None] + [col for col in adata.obs.columns
                               if 2 <= adata.obs[col].astype(str).nunique() <= 12]
        group = st.selectbox("Split by", group_opts, key="explore_group")
        if genes:
            st.plotly_chart(logic.expression_figure(logic.expression_frame(adata, genes, group), group),
                            key="explore_expr")
    with tab_obs:
        st.dataframe(adata.obs.head(300))
        st.download_button("Download the cell annotations (CSV)", logic.csv_text(adata.obs, index=True),
                           file_name="cell_annotations.csv")


# -- 9 explore results ------------------------------------------------------------------- #
def reference_key(reference) -> tuple:
    return (len(reference), hash(frozenset(reference))) if reference else (0, 0)


def page_explore_results() -> None:
    need_models()
    from grnbench.infer import load_edges

    st.info("Exploration of this one dataset, not a result and not a ranking of the models: what agrees "
            "or is recovered here describes these runs. A claim across datasets needs `grnbench compare` over "
            "independent datasets.")
    runs = S["runs"]
    ok = runs[runs["edges"].notna()] if "edges" in runs else runs.iloc[0:0]
    if ok.empty:
        st.warning("No model produced edges. See the errors in 6 · Models.")
        raise PageDone
    contexts = sorted(ok["context"].unique())
    with st.container(border=True, key="card-view"):
        c1, c2 = st.columns([1, 3]) if len(contexts) > 1 else (None, st.container())
        context = c1.selectbox("Cellular context", contexts, key="res_context") if c1 is not None else contexts[0]
        sel = ok[ok["context"] == context]
        methods = c2.multiselect("Models", sel["method"].tolist(), default=sel["method"].tolist(), key="res_methods")
    if not methods:
        st.info("Pick at least one model.")
        raise PageDone
    paths = sel.set_index("method")["edges"]
    edges = {}
    for m in methods:
        try:
            edges[m] = cached("edges", paths[m], lambda p=paths[m]: load_edges(p))
        except Exception as exc:  # noqa: BLE001
            st.warning(f"{md_escape(m)}: its edges could not be read ({err_text(exc)}).")
    methods = [m for m in methods if m in edges]
    if not methods:
        raise PageDone
    with st.expander("Reference network to compare with (optional)", icon=":material/rule:"):
        up = st.file_uploader("Reference network", type=["tsv", "csv", "txt", "gz"], key="res_ref")
        if S["plan"].goal == "per_cell_type":
            split = (scoring_screen() or {}).get("reference") or {}
            by_context = split.get("evaluation_by_context") or S.get("reference_by_context") or {}
            if up:
                by_context = read_upload(
                    "a context-specific reference (context, source and target columns)",
                    logic.read_pairs_by_context, save_upload(up, Path(S["workdir"]) / "inputs"))
            reference = by_context.get(context, by_context.get(context.split("=", 1)[-1]))
            which, warn = f"context-specific truth for {context}", None
        else:
            reference, which, warn = logic.reference_for_scoring(
                scoring_screen(), S.get("reference"),
                read_upload("a reference network (a source and a target column)", logic.read_pairs, save_upload(up, Path(S["workdir"]) / "inputs")) if up else None, up.name if up else "")
        if warn:
            st.warning(md_escape(warn))
        if reference:
            st.caption(f"Reference: {md_escape(which)} - {len(reference):,} links.")
        else:
            st.caption("No reference network: links are shown without a right/wrong flag.")
    import anndata as ad
    processed = sel["processed"].iloc[0]
    reference = logic.reference_like_prep(reference, processed)   # official gene names if this prep used them (D-030)
    genes = cached("genes", processed, lambda: pd.Index(ad.read_h5ad(processed, backed="r").var_names).astype(str))
    key = (tuple(str(paths[m]) for m in methods), reference_key(reference))

    tab_net, tab_edges, tab_agree, tab_pr, tab_tf = st.tabs(
        ["Network", "Top links", "Do the models agree?", "Precision-recall", "Per TF"])
    with tab_edges, guarded("list the edges"):
        c1, c2, c3, c4 = st.columns([2, 1, 1, 1])
        m = c1.selectbox("Model", methods, key="res_edges_model")
        tf = c2.text_input("TF", key="res_edges_tf")
        gene = c3.text_input("Gene contains", key="res_edges_gene")
        top = c4.number_input("Rows", 10, 5000, 200, step=50, key="res_edges_top")
        tbl = logic.edges_table(edges[m], reference, tf=tf or None, gene=gene or None, top=int(top))
        st.dataframe(tbl, hide_index=True)
        st.caption("Edges with the same score share a rank.")
        st.download_button("Download this table (CSV)", logic.csv_text(tbl), file_name=logic.safe_upload_name(f"{m}_edges.csv"))
    with tab_net, guarded("draw the network"):
        c1, c2, c3 = st.columns([2, 1, 1])
        m = c1.selectbox("Model", methods, key="res_net_model")
        tf = c2.text_input("Only this TF (optional)", key="res_net_tf")
        n = c3.slider("Edges drawn", 10, 150, 50, key="res_net_n")
        st.plotly_chart(logic.network_figure(edges[m], reference, top_n=n, tf=tf or None),
                        key="res_net")
        st.caption("Squares are TFs, circles are genes; arrows point from the regulator to its target, and green "
                   "edges are in the reference network. "
                   "Only the best-ranked edges are drawn. A name is printed only where it fits: hover any node for its name.")
    with tab_agree, guarded("compare the models"):
        k = st.slider("Compare the top", 50, 2000, 200, step=50, key="res_agree_k")
        if len(methods) < 2:
            st.info("Pick two or more models.")
        else:
            mat = cached("overlap", (key[0], k), lambda: logic.overlap_matrix(edges, k))
            for m, why in mat.attrs["skipped"].items():
                st.warning(f"{md_escape(m)} left out of the comparison: {md_escape(why)}.")
            if len(mat) < 2:
                st.info("Fewer than two models have scores that can be compared.")
            else:
                st.plotly_chart(logic.overlap_figure(mat, k), key="res_agree")
                sizes = mat.attrs["sizes"]
                st.caption("1.00 = the same edges, 0 = none in common. Models built on the same signal agree "
                           "more; agreement is not accuracy. Edges tied at the cut are all kept, so a set can be "
                           "larger than the number asked: "
                           + ", ".join(f"{md_escape(m)} {n:,}" for m, n in sizes.items()) + ".")
    with tab_pr, guarded("draw the precision-recall curves"):
        if not reference:
            st.info("Needs a reference network (1 · Data, or upload one above).")
        else:
            tfs = S.get("resolved_tfs", S.get("tfs"))
            fig = cached("pr", (*key, hash(tuple(sorted(map(str, tfs)))) if tfs else None),
                         lambda: logic.pr_figure(edges, reference, genes, tfs),
                         what="Scoring the models against the reference (about 30 s for 4 models x 1M edges)...")
            st.plotly_chart(fig, key="res_pr")
            st.caption("Precision against recall over the full TF x gene universe; the dotted line is what a "
                       "random ranking would give.")
    with tab_tf, guarded("compare the models TF by TF"):
        if not reference:
            st.info("Needs a reference network (1 · Data, or upload one above).")
        else:
            k = st.slider("Top predictions per TF", 5, 100, 20, key="res_tf_k")
            tbl = cached("tfrec", (*key, k), lambda: logic.tf_recovery_table(edges, reference, genes, k_per_tf=k),
                         what="Counting the recovered edges per TF...")
            if tbl.empty:
                st.info("None of the reference's regulators has stored edges for these models in this data.")
            else:
                st.plotly_chart(logic.tf_recovery_figure(tbl, k), key="res_tf")
                st.caption(f"Only reference regulators and targets that are genes of this data count. A random "
                           f"ranking would recover about {k / max(len(genes) - 1, 1):.1%}. Blank = the model stored "
                           "no edge for that TF. A TF has few reference targets, so one TF is an anecdote, not a claim.")
                c1, c2 = st.columns(2)
                tf = c1.selectbox("Look at one TF", tbl.index.tolist(), key="res_tf_pick")
                m = c2.selectbox("Model", methods, key="res_tf_model")
                top, missed, n_out = logic.tf_detail(edges[m], reference, tf, k, genes)
                st.dataframe(top, hide_index=True)
                st.write(f"**Reference targets of {md_escape(tf)} not in its top {k}** ({len(missed)}): "
                         + (", ".join(md_escape(g) for g in missed[:60]) + (" ..." if len(missed) > 60 else "")
                            if missed else "none"))
                if n_out:
                    st.caption(f"{n_out} more reference target(s) of {md_escape(tf)} are not genes of this data and are "
                               "left out.")


PAGES = {QUICK: page_quick, DATA: page_data, PROFILE: page_profile, PIPELINE: page_pipeline,
         COMPARE: page_compare, CLEAN: page_clean, MODELS: page_models, BENCHMARK: page_benchmark,
         EXPLORE_DATA: page_explore_data, EXPLORE_RESULTS: page_explore_results}
if S["step"] not in PAGES:
    S["step"] = QUICK
st.markdown(style.header_html(S["step"]), unsafe_allow_html=True)
try:
    if base_error:
        st.error(base_error + " Change it under Settings in the sidebar.", icon=":material/folder_off:")
    else:
        PAGES[S["step"]]()
except PageDone:
    pass
except Exception:        # a crash in one screen must not take the menu with it
    render_nav()
    raise
render_nav()
