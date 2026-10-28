"""The flag thresholds for TAP's metrics.

These are the single definition of TAP's thresholds, which were calibrated on the
variable regions of 934 post-Phase-I clinical-stage therapeutics (February 2026).
They are used to flag each metric and to draw the threshold lines on the web
application's plots.
"""

import math
from dataclasses import dataclass

#: TAP's metrics, by the abbreviations used in its output.
METRICS = {
    "L": "Total CDR Length",
    "PSH": "Patches of Surface Hydrophobicity",
    "PPC": "Patches of Positive Charge",
    "PNC": "Patches of Negative Charge",
    "SFvCSP": "Structural Fv Charge Symmetry Parameter",
}


@dataclass(frozen=True)
class Thresholds:
    """The flag regions of a metric.

    As their names suggest, `red_below` and `red_above` are strict, and
    `amber_up_to` and `amber_from` are inclusive.  A value is flagged red if it
    is below `red_below` or above `red_above`; amber if it is up to and
    including `amber_up_to`, or from `amber_from` up; and green otherwise.  So
    each amber region is closed, and a value on any threshold is flagged amber.

    A metric with no lower flag regions has `red_below` and `amber_up_to` set to
    -∞, and one with no upper flag regions has `amber_from` and `red_above` set
    to ∞.
    """

    red_below: int | float
    amber_up_to: int | float
    amber_from: int | float
    red_above: int | float

    @property
    def flags_low(self):
        """Whether the metric is flagged for low values."""
        return self.red_below > -math.inf

    @property
    def flags_high(self):
        """Whether the metric is flagged for high values."""
        return self.red_above < math.inf

    def flag(self, value):
        """Return the flag colour, "red", "amber" or "green", for a value.

        A metric that could not be calculated is flagged "grey", rather than
        falling through every comparison below to green.
        """
        if value is None or math.isnan(value):
            return "grey"
        if value < self.red_below or value > self.red_above:
            return "red"
        if value <= self.amber_up_to or value >= self.amber_from:
            return "amber"
        return "green"


THRESHOLDS = {
    "L": Thresholds(red_below=37, amber_up_to=43, amber_from=55, red_above=63),
    "PSH": Thresholds(
        red_below=95.68, amber_up_to=110.58, amber_from=168.23, red_above=211.99
    ),
    "PPC": Thresholds(
        red_below=-math.inf, amber_up_to=-math.inf, amber_from=1.13, red_above=2.81
    ),
    "PNC": Thresholds(
        red_below=-math.inf, amber_up_to=-math.inf, amber_from=1.538, red_above=3.853
    ),
    # Until it was defined here, SFvCSP's amber region was written as
    # -5.8 ≤ v ≤ -20, which is empty, so values from -20 to -5.8 were flagged
    # green.
    "SFvCSP": Thresholds(
        red_below=-20.0, amber_up_to=-5.8, amber_from=math.inf, red_above=math.inf
    ),
}


def assign_flag(metric, value):
    """Return the flag colour for a metric's value: "red", "amber" or "green", or
    "grey" if it could not be calculated.
    """
    return THRESHOLDS[metric].flag(value)
