"""Colours, type and Streamlit options of the interface, in one place.

``grnbench ui`` hands these to Streamlit as command-line options (a user's own ``--theme.*`` option wins), so
the look needs no config file next to the data. There is a light and a dark variant and Streamlit picks the one
the browser asks for.

The look is a lab instrument's: ink on a white page, one dark accent for the primary action and the current
selection, hairline borders, small radii, the operating system's own interface font and a monospaced face for
numbers, identifiers and commands. No web font is fetched: the interface runs on laptops and cluster nodes
without internet, and a font request would leave the machine.
"""
from __future__ import annotations

import json

ACCENT = "#1F4E8C"            # ink blue: white text on it is 8.3:1, so it is the fill of buttons in both modes
ACCENT_ON_DARK = "#8CB4F0"    # the accent as text or outline on a dark page (8.9:1 on the dark background)
# The accent as a fill on a dark page: ACCENT there is 2.3:1 against the background, too dim for a slider or a tab
# underline; this one is 3.3:1 on the page and still 5.7:1 for white text on it.
ACCENT_DARK_FILL = "#4067A3"
# Bars of a one-series chart: a chart cannot follow the light or dark variant, so one colour that reads on both
# backgrounds (5.9:1 on white, 3.3:1 on the dark page).
CHART_ACCENT = ACCENT_DARK_FILL

# The platform's interface font (San Francisco, Segoe UI, Roboto, Cantarell...) and its monospaced companion.
SANS = 'system-ui, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif'
MONO = 'ui-monospace, "SF Mono", "Cascadia Mono", "Segoe UI Mono", Menlo, Consolas, "Liberation Mono", monospace'

# Colour-blind safe (Okabe and Ito), the same palette the embedding maps use.
CATEGORICAL = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442", "#999999"]
# One hue, light to dark, ending near the accent.
SEQUENTIAL = ["#F3F6FB", "#DDE6F2", "#C0D1E8", "#9DB6DA", "#7999C8", "#5A7EB6", "#4067A3", "#2D548F", "#1F4278",
              "#14305A"]

# Shared by both variants.
THEME = {
    "font": SANS,
    "headingFont": SANS,
    "codeFont": MONO,
    "baseFontSize": "15",
    "baseRadius": "0.25rem",
    "buttonRadius": "0.25rem",
    "showSidebarBorder": "true",
    "showWidgetBorder": "true",
    "headingFontSizes": json.dumps(["1.6rem", "1.25rem", "1.12rem"]),
    "headingFontWeights": json.dumps([600, 600, 600]),
    "metricValueFontSize": "1.5rem",
    "metricValueFontWeight": "600",
    "chartCategoricalColors": json.dumps(CATEGORICAL),
    "chartSequentialColors": json.dumps(SEQUENTIAL),
}
# Streamlit draws a table row (and the header) 2.2 times the base font size high: 33 px at 15 px, 35 px at 16 px.
TABLE_ROW_PX = round(2.2 * int(THEME["baseFontSize"]))


def table_height(rows: int, cap: int) -> int:
    """Height in pixels that shows a header and ``rows`` rows of a table with no blank band, at most ``cap``."""
    return min(TABLE_ROW_PX * (rows + 1) + 3, cap)


# Per variant. Naming either variant (or ``--theme.base``) in a section of its own is what makes Streamlit follow
# the browser's light or dark setting; a plain ``--theme.primaryColor`` would pin one look for everyone.
LIGHT = {"primaryColor": ACCENT, "backgroundColor": "#FFFFFF", "secondaryBackgroundColor": "#F4F5F7",
         "textColor": "#16191F", "borderColor": "#D8DCE2", "dataframeBorderColor": "#E3E6EA",
         "dataframeHeaderBackgroundColor": "#F4F5F7", "codeBackgroundColor": "#F4F5F7", "codeTextColor": "#16191F",
         "linkColor": ACCENT, "greenColor": "#1E7A46", "orangeColor": "#B45309", "redColor": "#B42318",
         "yellowColor": "#B7791F", "blueColor": ACCENT}
# Warnings use the yellow: a muted amber instead of Streamlit's saturated default, which turns olive on a dark page.
DARK = {"primaryColor": ACCENT_DARK_FILL, "backgroundColor": "#0F1115", "secondaryBackgroundColor": "#171A20",
        "textColor": "#E4E6EA", "borderColor": "#2B3038", "dataframeBorderColor": "#262A31",
        "dataframeHeaderBackgroundColor": "#171A20", "codeBackgroundColor": "#171A20", "codeTextColor": "#E4E6EA",
        "linkColor": ACCENT_ON_DARK, "yellowColor": "#C9A13B"}
# This is a tool for the data of a lab: no usage statistics, and no "Deploy" button.
SERVER = {"browser.gatherUsageStats": "false", "client.toolbarMode": "minimal"}


def streamlit_flags(given=()) -> list[str]:
    """Command-line options for ``streamlit run`` that the caller has not already given.

    ``--theme.primaryColor`` (without a variant) replaces our colour in both variants; naming one variant replaces
    that variant's only. ``--theme.base`` means the caller brings their own theme: none of our colours is added.
    """
    taken = {str(a).split("=", 1)[0].lstrip("-") for a in given if str(a).startswith("--")}
    options = [(f"theme.{k}", v) for k, v in THEME.items()]
    if "theme.base" not in taken:
        for variant, colours in (("light", LIGHT), ("dark", DARK)):
            options += [(f"theme.{variant}.{k}", v) for k, v in colours.items() if f"theme.{k}" not in taken]
    options += list(SERVER.items())
    flags: list[str] = []
    for name, value in options:
        if name not in taken:
            flags += [f"--{name}", value]
    return flags
