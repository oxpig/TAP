import json
import subprocess

import pytest

# Abagovomab's variable domains, as in TAP's example usage.
SEQUENCE = (
    "QVKLQESGAELARPGASVKLSCKASGYTFTNYWMQWVKQRPGQGLDWIGAIYPGDGNTRYTHKFKGKATLTADKSSST"
    "AYMQLSSLASEDSGVYYCARGEGNYAWFAYWGQGTTVTVSS/"
    "DIELTQSPASLSASVGETVTITCQASENIYSYLAWHQQKQGKSPQLLVYNAKTLAGGVSSRFSGSGSGTHFSLKIKSLQPE"
    "DFGIYYCQHHYGILPTFGGGTKLEIK"
)


@pytest.mark.slow
def test_single_sequence(tmp_path):
    """Run TAP on a sequence, including modelling it with ABodyBuilder2, as the
    SAbPred web application does.
    """
    subprocess.run(
        ["TAP", "--seq", SEQUENCE, "--output", str(tmp_path), "--web", "--hscale", "0"],
        check=True,
    )
    results = json.loads((tmp_path / "TAP_Results_SingleSeqEntry_Fv1.json").read_text())
    fv1 = results["Fv1"]
    assert fv1["Total CDR Length"] == 46
    assert fv1["H3 Length"] == 12
    assert set(fv1["Flags"]) == {"L", "PSH", "PPC", "PNC", "SFvCSP"}
    for plot in ("CDRLen", "PSH", "PPC", "PNC", "SFvCSP"):
        assert (tmp_path / f"{plot}_D3_Template.json").is_file()
    assert (tmp_path / "Final_Models" / "Fv1_ABodyBuilder2_Model_Details.json").is_file()
