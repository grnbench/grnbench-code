"""Look and feel: one stylesheet, the page header and the brand mark.

Cosmetic only. Nothing in the interface depends on this CSS to work: it styles Streamlit's stable
``data-testid`` hooks and the ``st-key-*`` classes of the widgets this app names, and every colour is either
the accent or a translucent overlay of the page's own text colour, so it holds in a light and a dark browser.
Type, base colours and radii come from the Streamlit theme (``theme.py``); this sheet adds the hierarchy:
quiet monospaced labels, hairline rules, a segmented control for short choices, and a plain list for the menu.
"""
from __future__ import annotations

from html import escape

from grnbench import __version__
from grnbench.ui import steps, theme

CSS = """
:root {
  --gb-accent: __ACCENT__;            /* fills: the primary button, the selected segment (white text on it) */
  --gb-accent-text: __ACCENT__;       /* the accent as text or outline; lighter on a dark page, see below */
  --gb-good: #1E7A46;
  --gb-line: rgba(128, 128, 128, 0.32);
  --gb-hair: rgba(128, 128, 128, 0.20);
  --gb-wash: rgba(128, 128, 128, 0.08);
  --gb-mono: __MONO__;
}
/* Streamlit sets color-scheme on the app from the active theme, so light-dark() follows its light or dark variant. */
@supports (color: light-dark(red, blue)) {
  :root { --gb-accent: light-dark(__ACCENT__, __ACCENT_DARK_FILL__);
          --gb-accent-text: light-dark(__ACCENT__, __ACCENT_ON_DARK__); --gb-good: light-dark(#1E7A46, #5CC28A); }
}

/* ---- frame ------------------------------------------------------------------------------- */
.stApp { -webkit-font-smoothing: antialiased; -moz-osx-font-smoothing: grayscale; text-rendering: optimizeLegibility; }
[data-testid="stMainBlockContainer"] { max-width: 1240px; padding: 3.4rem 2.6rem 5rem; }
@media (max-width: 800px) { [data-testid="stMainBlockContainer"] { padding: 3.4rem 1rem 4rem; } }
[data-testid="stDecoration"], .stAppDeployButton, [data-testid="stAppDeployButton"] { display: none; }
[data-testid="stHeader"] { background: transparent; }
[data-testid="stMainBlockContainer"] h2 { margin-top: .4rem; letter-spacing: -.01em; }
[data-testid="stMainBlockContainer"] h3 { margin-top: 1.4rem; letter-spacing: -.005em; }
[data-testid="stCaptionContainer"] { line-height: 1.5; color: inherit; opacity: .72; }   /* a step darker than the theme's 60% grey */
[data-testid="stCaptionContainer"] p { color: inherit; }
code { font-family: var(--gb-mono); font-size: .86em; }

/* ---- page header: a quiet label, the title, one paragraph, a rule ------------------------- */
.gb-head { margin: 0 0 1.7rem; padding: 0 0 1.15rem; border-bottom: 1px solid var(--gb-hair); }
.gb-eyebrow { font-family: var(--gb-mono); font-size: .7rem; font-weight: 500; letter-spacing: .07em;
  text-transform: uppercase; opacity: .6; margin: 0 0 .55rem; display: flex; gap: .6rem; align-items: center; }
.gb-opt { border: 1px solid var(--gb-line); border-radius: 2px; padding: 0 .35rem; font-size: .62rem;
  letter-spacing: .06em; line-height: 1.5; }
.gb-title { font-size: 1.6rem; line-height: 1.2; font-weight: 600; letter-spacing: -.02em; margin: 0 0 .45rem; padding: 0; }
.gb-lede { font-size: .95rem; line-height: 1.55; opacity: .72; max-width: 48rem; margin: 0; }
.gb-title [data-testid="stHeaderActionElements"] { display: none; }

/* ---- sidebar: wordmark, then the screens as a plain list ---------------------------------- */
[data-testid="stSidebar"] [data-testid="stSidebarContent"] { padding: 0 .75rem 1.2rem; }
[data-testid="stSidebarHeader"] { height: 2.2rem; }
.gb-brand { display: flex; align-items: flex-start; gap: .6rem; margin: .1rem 0 1.2rem .4rem; }
.gb-brand svg { width: 20px; height: 20px; flex: none; margin-top: .15rem; }
.gb-brand b { font-size: 1.05rem; font-weight: 650; letter-spacing: -.01em; line-height: 1.2; }
.gb-ver { font-family: var(--gb-mono); font-size: .66rem; font-weight: 400; opacity: .55; margin-left: .45rem;
  letter-spacing: 0; }
.gb-brand small { display: block; font-size: .74rem; opacity: .6; line-height: 1.35; margin-top: .2rem; }
.gb-group { font-family: var(--gb-mono); font-size: .64rem; font-weight: 500; letter-spacing: .09em;
  text-transform: uppercase; opacity: .5; margin: 1.15rem 0 .3rem .6rem; }
[class*="st-key-nav-"] { margin: 0; }
[class*="st-key-nav-"] button { width: 100%; min-height: 0; padding: .3rem .6rem; border: 0; border-radius: 3px;
  background: transparent; box-shadow: none; justify-content: flex-start; }
[class*="st-key-nav-"] button > div { width: 100%; justify-content: flex-start; }
[class*="st-key-nav-"] button p { font-size: .88rem; font-weight: 450; text-align: left; margin: 0; }
[class*="st-key-nav-"] button:hover { background: var(--gb-wash); }
[class*="st-key-nav-"] button:focus-visible { box-shadow: inset 0 0 0 1px var(--gb-accent-text); }
[class*="st-key-nav-"] [data-testid="stIconMaterial"] { font-size: 1rem; margin-right: .25rem; opacity: .55; }
[class*="st-key-nav-todo-"] button p { opacity: .82; }
[class*="st-key-nav-done-"] [data-testid="stIconMaterial"] { color: var(--gb-good); opacity: 1; }
[class*="st-key-nav-cur-"] button { background: var(--gb-wash); box-shadow: inset 2px 0 0 var(--gb-accent-text); }
[class*="st-key-nav-cur-"] button p { font-weight: 600; }
[class*="st-key-nav-cur-"] [data-testid="stIconMaterial"] { color: var(--gb-accent-text); opacity: 1; }
[data-testid="stSidebar"] [data-testid="stPopoverButton"],
[data-testid="stSidebar"] [data-testid="stExpander"] summary { font-size: .86rem; }
[data-testid="stSidebar"] [data-testid="stPopoverButton"] { justify-content: flex-start; padding-left: .7rem; }
[data-testid="stSidebar"] [data-testid="stPopoverButton"] > div { justify-content: flex-start; width: 100%; }
[data-testid="stSidebar"] [data-testid="stPopoverButton"] > div :is(div, span) { justify-content: flex-start; }
/* the three tools under the menu look alike: hairline box, no fill, regular weight */
[data-testid="stSidebar"] [data-testid="stExpander"] details { border: 1px solid var(--gb-line); background: transparent; }
[data-testid="stSidebar"] [data-testid="stExpander"] summary { background: transparent; }
[data-testid="stSidebar"] :is([data-testid="stPopoverButton"], [data-testid="stExpander"] summary) p { font-weight: 450; }
.gb-side-note { font-size: .78rem; opacity: .62; line-height: 1.4; margin: .2rem .3rem 0; }

/* ---- cards: a hairline box, a small index, a title, one line under it --------------------- */
[data-testid="stVerticalBlockBorderWrapper"], [class*="st-key-card"] { border-radius: 4px; }
[class*="st-key-card"] { padding: .25rem .4rem .4rem; }
.gb-card-title { display: flex; align-items: center; gap: .6rem; font-size: .98rem; font-weight: 600;
  letter-spacing: -.005em; margin: .1rem 0 .1rem; }
.gb-num { display: inline-flex; align-items: center; justify-content: center; width: 1.5rem; height: 1.5rem;
  background: var(--gb-wash); border-radius: 3px; font-family: var(--gb-mono); font-size: .72rem;
  font-weight: 500; opacity: .8; flex: none; font-variant-numeric: tabular-nums; }
.gb-card-sub { font-size: .86rem; opacity: .66; margin: 0 0 .6rem 2.15rem; line-height: 1.45; }
/* the quick run's panel: what will run, then the Run button; it stays in view while the inputs scroll */
.st-key-run-panel { padding: .25rem .4rem .45rem; }
/* the panel sits in a wrapper as tall as itself: the wrapper is what sticks, inside the stretched column */
[data-testid="stLayoutWrapper"]:has(> .st-key-run-panel), .st-key-run-panel:not([data-testid="stLayoutWrapper"] > *) {
  position: sticky; top: 3.6rem; z-index: 2; }
[data-testid="stColumn"]:has(.st-key-run-panel) { align-self: stretch; }
[data-testid="stColumn"]:has(.st-key-run-panel) > [data-testid="stVerticalBlock"] { height: 100%; }
.gb-kv { margin: .5rem 0 .9rem; }
.gb-kv-row { display: flex; justify-content: space-between; align-items: baseline; gap: 1rem; padding: .42rem 0;
  border-top: 1px solid var(--gb-hair); font-size: .88rem; line-height: 1.35; }
.gb-kv-row:last-child { border-bottom: 1px solid var(--gb-hair); }
.gb-kv dt { opacity: .62; font-weight: 400; flex: none; }
.gb-kv dd { margin: 0; text-align: right; font-weight: 500; overflow-wrap: break-word; min-width: 0; }
/* too narrow for two columns (a laptop half screen with the menu open): inputs first, then the panel, in flow */
@media (max-width: 1100px) {
  [data-testid="stHorizontalBlock"]:has(> [data-testid="stColumn"] .st-key-run-panel) { flex-direction: column; gap: 1rem; }
  [data-testid="stHorizontalBlock"]:has(> [data-testid="stColumn"] .st-key-run-panel) > [data-testid="stColumn"] {
    width: 100% !important; flex: 1 1 auto !important; min-width: 100% !important; }
  [data-testid="stLayoutWrapper"]:has(> .st-key-run-panel), .st-key-run-panel { position: static !important; }
}
.st-key-empty-state { padding: 1.6rem .8rem 1.3rem; border-style: dashed !important; }
.st-key-empty-state [data-testid="stVerticalBlock"] { gap: .5rem; }
.st-key-empty-state [data-testid="stMarkdownContainer"] { text-align: center; }
.st-key-empty-state [data-testid="stMarkdownContainer"] h2 { font-size: 1.5rem; opacity: .35; margin: 0; padding: 0; }
.st-key-empty-state [data-testid="stMarkdownContainer"] h3 { font-size: 1.05rem; margin: 0 0 .1rem; padding: 0; }
.st-key-empty-state [data-testid="stMarkdownContainer"] p { opacity: .72; max-width: 36rem; margin: 0 auto; line-height: 1.55; }

/* ---- radios that choose one of a few options: a row of square-cornered option buttons ---------
   Separate boxes with a small gap, not joined segments: long options wrap on a narrow window, and joined
   segments then break their corners. */
:is([class*="st-key-"][class*="_source"], [class*="st-key-"][class*="_preset"], [class*="st-key-"][class*="_goal"], .st-key-explore_stage,
    .st-key-explore_method, .st-key-bench_metric) [data-testid="stRadioGroup"] { gap: .35rem; flex-wrap: wrap; }
:is([class*="st-key-"][class*="_source"], [class*="st-key-"][class*="_preset"], [class*="st-key-"][class*="_goal"], .st-key-explore_stage,
    .st-key-explore_method, .st-key-bench_metric) label[data-testid="stRadioOption"] {
  border: 1px solid var(--gb-line); border-radius: 4px; padding: .3rem .85rem; margin: 0; }
:is([class*="st-key-"][class*="_source"], [class*="st-key-"][class*="_preset"], [class*="st-key-"][class*="_goal"], .st-key-explore_stage,
    .st-key-explore_method, .st-key-bench_metric) label[data-testid="stRadioOption"] > div > div:first-child { display: none; }
:is([class*="st-key-"][class*="_source"], [class*="st-key-"][class*="_preset"], [class*="st-key-"][class*="_goal"], .st-key-explore_stage,
    .st-key-explore_method, .st-key-bench_metric) label[data-testid="stRadioOption"]:hover { background: var(--gb-wash); }
:is([class*="st-key-"][class*="_source"], [class*="st-key-"][class*="_preset"], [class*="st-key-"][class*="_goal"], .st-key-explore_stage,
    .st-key-explore_method, .st-key-bench_metric) label[data-testid="stRadioOption"][data-selected="true"] {
  background: color-mix(in srgb, var(--gb-accent-text) 10%, transparent); border-color: var(--gb-accent-text);
  box-shadow: inset 0 0 0 1px var(--gb-accent-text); }
/* a chosen option is tinted and outlined, never filled: a solid fill is reserved for the button that acts */
:is([class*="st-key-"][class*="_source"], [class*="st-key-"][class*="_preset"], [class*="st-key-"][class*="_goal"], .st-key-explore_stage,
    .st-key-explore_method, .st-key-bench_metric) label[data-selected="true"] p { color: var(--gb-accent-text); font-weight: 600; }
:is([class*="st-key-"][class*="_source"], [class*="st-key-"][class*="_preset"], [class*="st-key-"][class*="_goal"], .st-key-explore_stage,
    .st-key-explore_method, .st-key-bench_metric) label[data-testid="stRadioOption"] p { font-size: .88rem; }

/* ---- native elements --------------------------------------------------------------------- */
/* a notice is a rule in its own colour, not a coloured slab: the container carries the colour of its text */
[data-testid="stAlertContainer"] { border-radius: 3px; background: transparent !important;
  border: 1px solid color-mix(in srgb, currentColor 30%, transparent); border-left: 3px solid currentColor; }
[data-testid="stMetric"] { padding: .15rem .15rem; }
[data-testid="stMetricLabel"] p { font-size: .82rem; font-weight: 500; opacity: .7; }
/* four headline numbers beside an open menu leave each card narrow: wrap a label or a delta, never cut it */
[data-testid="stMetricLabel"] :is(div, p), [data-testid="stMetricDelta"] :is(div, p) {
  white-space: normal; overflow: visible; text-overflow: clip; word-break: normal; overflow-wrap: normal; }
[data-testid="stMetricValue"] { letter-spacing: -.015em; font-variant-numeric: tabular-nums; }
[data-testid="stMetricValue"] > div { white-space: normal; overflow: visible; text-overflow: clip; line-height: 1.2; }
[data-testid="stMetricDelta"] { background: transparent !important; padding: 0 !important; font-size: .8rem;
  font-variant-numeric: tabular-nums; }
[data-testid="stExpander"] details { border-radius: 4px; }
[data-testid="stExpander"] summary p { font-size: .9rem; font-weight: 500; }
[data-testid="stExpander"] summary [data-testid="stIconMaterial"] { opacity: .6; }
[data-testid="stTabs"] [role="tab"] p { font-size: .9rem; font-weight: 500; }
[data-testid="stTabs"] [role="tab"][aria-selected="true"] p, [data-testid="stSliderThumbValue"] { color: var(--gb-accent-text); }
[data-testid="stFileUploaderDropzone"] { border-radius: 4px; background: transparent; border: 1px dashed var(--gb-line); }
[data-testid="stCode"] pre { border-radius: 4px; }
button[kind="primary"], button[kind="secondary"] { font-weight: 500; }
/* the theme darkens a primary button to near-black on hover; a step is enough */
[data-testid="stBaseButton-primary"]:hover:not(:disabled) { background-color: color-mix(in srgb, var(--gb-accent) 86%, #000);
  border-color: color-mix(in srgb, var(--gb-accent) 86%, #000); }
/* a row of headline numbers keeps two per line on a narrow window (or beside the open menu on a laptop half
   screen) instead of four cards too narrow for their labels, and on a phone instead of one card per row */
@media (max-width: 1000px) {
  [data-testid="stHorizontalBlock"]:has(> [data-testid="stColumn"] [data-testid="stMetric"]) { flex-direction: row; flex-wrap: wrap; gap: .6rem; }
  [data-testid="stHorizontalBlock"]:has(> [data-testid="stColumn"] [data-testid="stMetric"]) > [data-testid="stColumn"] {
    flex: 1 1 calc(50% - .6rem) !important; min-width: calc(50% - .6rem) !important; width: auto !important; }
}
@media (max-width: 640px) { [data-testid="stMetricValue"] { font-size: 1.3rem; } }
.gb-foot { border-top: 1px solid var(--gb-hair); margin: 2.4rem 0 1rem; }
.gb-hint { font-size: .86rem; opacity: .68; }
"""

# Three nodes and two edges in the page's own text colour: a regulator and its two targets.
BRAND_SVG = (
    '<svg viewBox="0 0 20 20" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.4">'
    '<path d="M7.6 8.7 13 5.7M7.6 11.3 13 14.3" stroke-linecap="round"/>'
    '<rect x="1.5" y="7" width="6" height="6" rx=".8" fill="currentColor" stroke="none"/>'
    '<circle cx="15.6" cy="4.6" r="2.5"/><circle cx="15.6" cy="15.4" r="2.5"/></svg>'
)


def stylesheet() -> str:
    return "<style>" + (CSS.replace("__ACCENT_ON_DARK__", theme.ACCENT_ON_DARK)
                        .replace("__ACCENT_DARK_FILL__", theme.ACCENT_DARK_FILL).replace("__ACCENT__", theme.ACCENT)
                        .replace("__MONO__", theme.MONO)) + "</style>"


def brand_html() -> str:
    return ('<div class="gb-brand">' + BRAND_SVG +
            f'<div><b>GRNBench</b><span class="gb-ver">v{__version__}</span>'
            '<small>Context-aware cleaning for<br>gene regulatory network inference</small></div></div>')


def group_html(label: str) -> str:
    return f'<div class="gb-group">{label}</div>'


def header_html(step_key: str) -> str:
    """Eyebrow, title and lede of a screen; the stylesheet rides along so it is loaded before anything is drawn."""
    s = steps.BY_KEY[step_key]
    pos = steps.position(step_key)
    eyebrow = f"Step {pos[0]} of {pos[1]} · {s.short}" if pos else (s.group if step_key == steps.QUICK else f"{s.group} · {s.short}")
    opt = '<span class="gb-opt">Optional</span>' if s.optional else ""
    return (stylesheet() + f'<div class="gb-head"><div class="gb-eyebrow">{eyebrow}{opt}</div>'
            f'<h1 class="gb-title">{s.title}</h1><p class="gb-lede">{s.lede}</p></div>')


def summary_html(rows) -> str:
    """A short label: value list (the run panel's summary); values are escaped, they can be file names."""
    items = "".join(f'<div class="gb-kv-row"><dt>{escape(str(k))}</dt><dd>{escape(str(v))}</dd></div>'
                    for k, v in rows)
    return f'<dl class="gb-kv">{items}</dl>'


def card_title_html(number: int | None, title: str, sub: str = "") -> str:
    """Heading of a card: a small index, a title and, below, one line saying what the card is for."""
    badge = f'<span class="gb-num">{number}</span>' if number is not None else ""
    out = f'<div class="gb-card-title">{badge}<span>{title}</span></div>'
    if sub:
        left = "2.15rem" if number is not None else "0"
        out += f'<div class="gb-card-sub" style="margin-left:{left}">{sub}</div>'
    return out
