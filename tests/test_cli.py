import json
import shutil
import subprocess
from pathlib import Path

MODELS = Path(__file__).resolve().parent / "data" / "models"


def test_help():
    result = subprocess.run(["TAP", "--help"], capture_output=True, text=True, check=True)
    assert "--seq" in result.stdout


def test_model_mode(tmp_path):
    models = tmp_path / "models"
    shutil.copytree(MODELS, models)
    output = tmp_path / "output"
    subprocess.run(["TAP", "--models", str(models), "--output", str(output)], check=True)
    results = json.loads((output / "TAP_Results_Multientry.json").read_text())
    assert results == {
        "Abagovomab": {"Tot_CDR_Len": 46, "PSH": 139.066, "PPC": 0.0, "PNC": 0.2534, "SFvCSP": 8.61},
        "Abrilumab": {"Tot_CDR_Len": 45, "PSH": 112.4051, "PPC": 0.0, "PNC": 0.7359, "SFvCSP": -6.0},
        "Cinrebafusp": {"Tot_CDR_Len": 47, "PSH": 112.5333, "PPC": 0.2487, "PNC": 0.0687, "SFvCSP": 9.3},
    }
    assert (models / "Final_Models" / "Abagovomab.pdb").is_file()
