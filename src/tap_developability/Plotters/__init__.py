from tap_developability.thresholds import THRESHOLDS


def set_threshold_lines(graph, metric):
    """Draw a metric's threshold lines on a plot template at its thresholds.

    The templates' first data series holds the x positions of the threshold
    lines, from left to right: red, amber, amber and red for two-sided metrics,
    in columns 0, 2, 3 and 4; and two lines, in columns 0 and 2, for one-sided
    metrics.
    """
    thresholds = THRESHOLDS[metric]
    if thresholds.flags_low and thresholds.flags_high:
        lines = {
            0: thresholds.red_below,
            2: thresholds.amber_up_to,
            3: thresholds.amber_from,
            4: thresholds.red_above,
        }
    elif thresholds.flags_high:
        lines = {0: thresholds.amber_from, 2: thresholds.red_above}
    else:
        lines = {0: thresholds.red_below, 2: thresholds.amber_up_to}
    for row in graph["data"]["data01"]:
        for column, x in lines.items():
            row[column] = x
