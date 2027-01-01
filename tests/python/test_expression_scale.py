"""gear.expression_scale: the expression scale a plot actually shows (#1406)."""

import pytest
from gear import metadata_fields as mf
from gear.expression_scale import expression_scale

NATURAL, LOG2, LOG10 = mf.LOG_TRANSFORMATIONS[1:]


@pytest.mark.parametrize(
    "stored, log_base, label",
    [(NATURAL, "e", "natural log"), (LOG2, "2", "log2"), (LOG10, "10", "log10")],
)
def test_logged_before_upload(stored, log_base, label):
    assert expression_scale(stored) == {"log_base": log_base, "label": label, "source": "stored"}


@pytest.mark.parametrize("stored", ["No Transformation", None])
def test_unlogged_or_unknown_without_applied_log_is_none(stored):
    """Show no scale rather than guess: raw values, and datasets with no stored value yet."""
    assert expression_scale(stored) is None


@pytest.mark.parametrize("stored", ["No Transformation", None])
@pytest.mark.parametrize("applied, label", [("e", "natural log"), ("2", "log2"), ("10", "log10")])
def test_log_applied_by_the_tool(stored, applied, label):
    assert expression_scale(stored, applied_log_base=applied) == {
        "log_base": applied, "label": label, "source": "applied",
    }


def test_stored_log_wins_over_applied_log():
    """Tools never log data that is already logged, so the stored scale is what is drawn."""
    assert expression_scale(LOG10, applied_log_base="2") == {"log_base": "10", "label": "log10", "source": "stored"}


def test_unrecognized_stored_value_is_none():
    assert expression_scale("something else") is None
