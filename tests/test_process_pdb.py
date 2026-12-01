import importlib
import sys

import pytest

from tap_developability.structure.process_pdb import get_modelling_details


def test_modelling_details(fv_model):
    model = fv_model("Abagovomab")
    details = get_modelling_details(str(model), type="antibody", save=True)

    # DSSP ran, and annotated every residue.
    assert details["dssp_message"] == ""
    assert {chain: len(p) for chain, p in details["dssp_properties"].items()} == {
        "H": 119,
        "L": 107,
    }
    assert (model.parent / "modelling_details.jsonp").is_file()
    assert details["imgt_CDRH_ranges"] == [25, 32, 50, 57, 96, 107]

    # The SAbPred viewer reads the liabilities in ABDB's format.
    assert details["n_possible_seq_liabilities"] == 11
    assert [liability[0] for liability in details["sequence_liabilities"]] == [
        "Met oxidation (M)",
        "Trp oxidation (W)",
        "Trp oxidation (W)",
        "Trp oxidation (W)",
        "Trp oxidation (W)",
        "Asn deamidation (NG NS NT)",
        "Asp isomerisation (DG DS DT DD DH)",
    ]
    assert (model.parent / "sequence_liabilities.csv").is_file()


def test_missing_anarci(monkeypatch):
    """Without ANARCI, as after a PyPI install, the error says where to get it."""
    monkeypatch.setitem(sys.modules, "anarci", None)
    monkeypatch.delitem(sys.modules, "tap_developability.structure.process_pdb")
    with pytest.raises(ModuleNotFoundError, match="Bioconda, not PyPI"):
        importlib.import_module("tap_developability.structure.process_pdb")
