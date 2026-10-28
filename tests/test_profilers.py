"""Regression tests on fixed ABodyBuilder2 models of clinical-stage antibodies."""

import pytest
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

from tap_developability.CDR_Profiler.CDR_Assigner import main as cdr_profile
from tap_developability.Hydrophobicity_and_Charge_Profiler.Hydrophobicity_and_Charge_Assigner import (  # noqa: E501
    CreateAnnotation,
)
from tap_developability.Hydrophobicity_and_Charge_Profiler.surface import (
    side_chain_accessibility,
)

# PSH, PPC, PNC and SFvCSP, with the Kyte & Doolittle scale.
METRICS = {
    "Abagovomab": (139.066, 0.0, 0.2534, 8.61),
    "Abrilumab": (112.4051, 0.0, 0.7359, -6.0),
    "Cinrebafusp": (112.5333, 0.2487, 0.0687, 9.3),
}
CDR_LENGTHS = {
    "Abagovomab": {"cdrh1": 8, "cdrh2": 8, "cdrh3": 12, "cdrl1": 6, "cdrl2": 3, "cdrl3": 9},
    "Abrilumab": {"cdrh1": 8, "cdrh2": 8, "cdrh3": 11, "cdrl1": 6, "cdrl2": 3, "cdrl3": 9},
    "Cinrebafusp": {"cdrh1": 8, "cdrh2": 8, "cdrh3": 13, "cdrl1": 6, "cdrl2": 3, "cdrl3": 9},
}


@pytest.mark.parametrize("name", METRICS)
def test_surface_metrics(fv_model, name):
    model = fv_model(name)
    stats = CreateAnnotation(
        0, 7.4, str(model), str(model.with_suffix(".pkl")), "IG", "imgt", str(model.parent),
        verbose=False,
    )[0]
    psh, ppc, pnc, sfvcsp = METRICS[name]
    assert stats["Patch_Hydrophob_CDR"] == pytest.approx(psh, abs=1e-4)
    assert stats["Patch_Pos_Charge_CDR"] == pytest.approx(ppc, abs=1e-4)
    assert stats["Patch_Neg_Charge_CDR"] == pytest.approx(pnc, abs=1e-4)
    assert stats["SFvCSP"] == pytest.approx(sfvcsp, abs=1e-2)


def test_buried_residue_accessibility(fv_model):
    # `psa` gave NaN for this buried methionine, which truncated the heavy chain
    # for every metric.
    relative, absolute = side_chain_accessibility(fv_model("Cinrebafusp"))
    assert relative["H"]["91"] == 0.0
    assert absolute["H"]["91"] == 0.0


@pytest.mark.parametrize("name", CDR_LENGTHS)
def test_cdr_lengths(fv_model, name):
    model = fv_model(name)
    (model.parent / "Outputs").mkdir()
    lengths = {}
    for chain in PDBParser(QUIET=True).get_structure(name, model)[0]:
        sequence = "".join(seq1(r.get_resname()) for r in chain)
        _, _, chain_lengths = cdr_profile(
            f"{name}_{chain.id}", sequence, chain.id, str(model.parent), verbose=False
        )
        lengths |= chain_lengths["imgt"]
    assert lengths == CDR_LENGTHS[name]
