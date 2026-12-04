"""
The expression scale a plot shows, so plots can name it (#1406).

A plot's values can be logged in two ways:
  - "stored": the data were logged before upload, as recorded in dataset.log_transformation
  - "applied": the plotting tool logged unlogged data itself

When neither applies (raw values, or a dataset whose log_transformation is still NULL), the
scale is unknown and plots show none rather than guess.
"""

from gear.metadata_fields import LOG_BASE_NAMES

# Names for plot labels, such as "expression of Sox2 (log2)". The natural log is spelled out,
# because in sans-serif fonts "ln" reads like "In".
SCALE_LABELS = {"e": "natural log", "2": "log2", "10": "log10"}


def expression_scale(log_transformation: str | None, applied_log_base: str | None = None) -> dict | None:
    """
    Return the scale of the plotted expression values, or None if it is unknown.

    Args:
        log_transformation: the dataset's stored value, such as "log2 transformation", or None.
        applied_log_base: the log base ("e", "2" or "10") the tool applied to unlogged data, if any.
            Ignored when the data are already logged, since tools never log them again.

    Returns:
        {"log_base": "2", "label": "log2", "source": "stored"} or "source": "applied", or None.
    """
    log_base = LOG_BASE_NAMES.get(log_transformation)
    source = "stored"
    if not log_base:
        log_base = applied_log_base
        source = "applied"
    if log_base not in SCALE_LABELS:
        return None
    return {"log_base": log_base, "label": SCALE_LABELS[log_base], "source": source}
