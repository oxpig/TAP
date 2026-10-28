import math

import pytest

from tap_developability.Plotters import set_threshold_lines
from tap_developability.Plotters.PPC_D3_Template import ppc_graph
from tap_developability.Plotters.PSH_D3_Template import psh_graph
from tap_developability.Plotters.SFvCSP_D3_Template import sfvcsp_graph
from tap_developability.thresholds import METRICS, assign_flag


@pytest.mark.parametrize(
    "metric, value, flag",
    [
        ("L", 36, "red"),
        ("L", 37, "amber"),
        ("L", 43, "amber"),
        ("L", 44, "green"),
        ("L", 63, "amber"),
        ("L", 64, "red"),
        ("PSH", 95.0, "red"),
        ("PSH", 100.0, "amber"),
        ("PSH", 139.0, "green"),
        ("PSH", 180.0, "amber"),
        ("PSH", 212.0, "red"),
        ("PPC", 0.0, "green"),
        ("PPC", 1.13, "amber"),
        ("PPC", 2.82, "red"),
        ("PNC", 1.5, "green"),
        ("PNC", 3.853, "amber"),
        ("PNC", 3.86, "red"),
        ("SFvCSP", -20.1, "red"),
        ("SFvCSP", -20.0, "amber"),
        # The amber region was empty until the thresholds were defined once.
        ("SFvCSP", -6.0, "amber"),
        ("SFvCSP", -5.8, "amber"),
        ("SFvCSP", -5.7, "green"),
        ("SFvCSP", 30.0, "green"),
    ],
)
def test_assign_flag(metric, value, flag):
    assert assign_flag(metric, value) == flag


@pytest.mark.parametrize("value", [math.nan, None])
@pytest.mark.parametrize("metric", METRICS)
def test_uncomputable_metric_is_flagged_grey(metric, value):
    assert assign_flag(metric, value) == "grey"


@pytest.mark.parametrize(
    "graph, metric, lines",
    [
        (psh_graph, "PSH", {0: 95.68, 2: 110.58, 3: 168.23, 4: 211.99}),
        (ppc_graph, "PPC", {0: 1.13, 2: 2.81}),
        (sfvcsp_graph, "SFvCSP", {0: -20.0, 2: -5.8}),
    ],
)
def test_threshold_lines(graph, metric, lines):
    set_threshold_lines(graph, metric)
    for row in graph["data"]["data01"]:
        assert {column: row[column] for column in lines} == lines
