"""Scientific goal contract for preprocessing and GRN evaluation.

The goal answers *which network the user is asking for*.  ``context_scope``
remains the lower-level execution choice.  Keeping the two separate prevents a
screen from comparing pooled and context-specific networks as if they had the
same truth.
"""
from __future__ import annotations

GOAL_SCHEMA_VERSION = 1
GOALS = ("pooled", "per_cell_type")
DEFAULT_GOAL = "pooled"
GOAL_CONTEXT_SCOPE = {"pooled": "pooled", "per_cell_type": "per_cell_type"}


def validate_goal(goal: str | None) -> str:
    """Return the canonical v1 goal or raise an actionable error."""
    value = DEFAULT_GOAL if goal is None else str(goal).strip()
    if value not in GOALS:
        allowed = ", ".join(GOALS)
        raise ValueError(f"unknown goal {value!r}; choose one of: {allowed}")
    return value


def context_scope_for_goal(goal: str | None) -> str:
    return GOAL_CONTEXT_SCOPE[validate_goal(goal)]


def validate_goal_context(goal: str | None, context_scope: str | None) -> str:
    """Refuse a plan whose execution scope answers a different question."""
    resolved = validate_goal(goal)
    expected = GOAL_CONTEXT_SCOPE[resolved]
    if context_scope is not None and context_scope != expected:
        raise ValueError(
            f"goal={resolved!r} requires context_scope={expected!r}; "
            f"got context_scope={context_scope!r}. Change --goal rather than "
            "comparing networks with different scientific targets."
        )
    return resolved


def validate_truth_for_goal(
    goal: str | None,
    *,
    reference_pairs=None,
    reference_pairs_by_context=None,
) -> str:
    """Refuse pooled/context truth mismatches before screening starts."""
    resolved = validate_goal(goal)
    has_pooled = bool(reference_pairs)           # an empty pooled set is no truth (screen treats it as none)
    has_context = reference_pairs_by_context is not None
    if resolved == "per_cell_type" and has_pooled:
        raise ValueError(
            "goal='per_cell_type' needs reference_pairs_by_context keyed by cell type; "
            "a pooled reference cannot score context-specific networks"
        )
    return resolved


def reference_for_context(reference_pairs_by_context, context_name, context_value=None):
    """Return one context's truth while accepting the two public key forms.

    A per-cell-type run is named ``cell_type=alpha`` while callers commonly
    key a reference file by either that full name or the label ``alpha``.  The
    screening and final-benchmark paths must resolve those names identically.
    If both aliases are present they must describe the same truth; silently
    choosing one would make the score depend on dictionary spelling/order.
    """
    if reference_pairs_by_context is None:
        return None
    name = str(context_name)
    aliases = [name]
    if "=" in name:
        aliases.append(name.split("=", 1)[1])
    if context_value is not None:
        aliases.append(str(context_value))
    aliases = list(dict.fromkeys(aliases))
    found = [(key, reference_pairs_by_context[key])
             for key in aliases if key in reference_pairs_by_context]
    if not found:
        return None
    first_key, first = found[0]
    for key, value in found[1:]:
        if set(value) != set(first):
            raise ValueError(
                f"conflicting context-specific references for aliases "
                f"{first_key!r} and {key!r}"
            )
    return first
