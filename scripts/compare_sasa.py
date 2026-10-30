"""Compare TAP's surface metrics across implementations.

Calculates TAP's structure-based metrics (PSH, PPC, PNC and SFvCSP) for a
directory of hydrogen-free, IMGT-numbered Fv models, such as ABodyBuilder2's,
with the importable TAP and with the TAP in another source tree, such as a
checkout from before `psa` was replaced with FreeSASA:

    git worktree add /tmp/tap-psa <commit>
    python scripts/compare_sasa.py models/ --baseline /tmp/tap-psa

The baseline's `psa` must be on `PATH`.  Every value that `CreateAnnotation`
returns is compared, not just the four flagged metrics.  With `--psa`, the
side-chain accessibility of each residue is also compared directly with `psa`'s
output.

This is a development aid and is not part of the package.
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

METRICS = {
    "PSH": "Patch_Hydrophob_CDR",
    "PPC": "Patch_Pos_Charge_CDR",
    "PNC": "Patch_Neg_Charge_CDR",
    "SFvCSP": "SFvCSP",
}


def compute(models):
    """Calculate the statistics for each model with the importable TAP."""
    from tap_developability.Hydrophobicity_and_Charge_Profiler.Hydrophobicity_and_Charge_Assigner import (  # noqa: E501
        CreateAnnotation,
    )

    results = {}
    with tempfile.TemporaryDirectory() as tmp:
        for model in sorted(Path(models).glob("*.pdb")):
            # CreateAnnotation writes an annotated copy beside its input.
            path = shutil.copy(model, tmp)
            output = os.path.join(tmp, "stats.pkl")
            stats = CreateAnnotation(0, 7.4, path, output, "IG", "imgt", tmp, verbose=False)
            results[model.stem] = stats[0]
    return results


def baseline(source_tree, models):
    """Calculate the statistics with the TAP in another source tree."""
    env = dict(os.environ, PYTHONPATH=str(Path(source_tree).resolve() / "src"))
    output = subprocess.run(
        [sys.executable, __file__, models, "--compute-only"],
        env=env,
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    return json.loads(output.splitlines()[-1])


def psa_accessibility(model):
    """Parse `psa`'s relative and absolute side-chain accessibilities, by chain.

    `psa` doesn't print chain identifiers, so, as TAP did, take the residues to
    be in the heavy chain until the residue number drops, and then in the light.
    """
    relative, absolute = {}, {}
    output = subprocess.run(
        ["psa", "-t", model], check=True, capture_output=True, text=True
    ).stdout
    chain, last = "H", -1
    for line in output.splitlines():
        if line.startswith("ACCESS"):
            number = int(line[6:11])
            if number < last:
                chain = "L"
            last = number
            residue_id = line[6:12].replace(" ", "")
            absolute.setdefault(chain, {})[residue_id] = float(line[55:61])
            relative.setdefault(chain, {})[residue_id] = float(line[61:67])
    return relative, absolute


def compare_residues(models):
    """Compare FreeSASA's side-chain accessibilities with `psa`'s, per residue."""
    from tap_developability.Hydrophobicity_and_Charge_Profiler.surface import (
        side_chain_accessibility,
    )

    paths = sorted(Path(models).glob("*.pdb"))
    count, differences = 0, []
    for model in paths:
        old = psa_accessibility(model)
        new = side_chain_accessibility(model)
        for kind, a, b in zip(("relative", "absolute"), old, new):
            for chain in sorted(set(a) | set(b)):
                for residue in sorted(set(a.get(chain, {})) | set(b.get(chain, {}))):
                    x = a.get(chain, {}).get(residue)
                    y = b.get(chain, {}).get(residue)
                    count += 1
                    if x != y:
                        differences.append((model.stem, kind, chain, residue, x, y))
    print(f"\n## Per-residue accessibility, FreeSASA vs `psa` ({len(paths)} models)\n")
    print(f"{count} values compared, {len(differences)} differ.")
    for difference in differences:
        print("- %s %s %s%s: %s → %s" % difference)


def report(name, reference, new):
    from tap_developability.thresholds import assign_flag

    models = sorted(set(reference) & set(new))
    missing = sorted(set(reference) ^ set(new))
    print(f"\n## FreeSASA vs {name} ({len(models)} models)\n")
    if missing:
        print(f"Calculated by only one: {', '.join(missing)}\n")
    print("| Metric | Max abs. diff. | Flag changes |")
    print("| --- | --- | --- |")
    for metric, key in METRICS.items():
        old = [reference[m][key] for m in models]
        values = [new[m][key] for m in models]
        diff = max(abs(a - b) for a, b in zip(old, values))
        flips = sum(assign_flag(metric, a) != assign_flag(metric, b) for a, b in zip(old, values))
        print(f"| {metric} | {diff:.4f} | {flips} |")

    # JSON round trips turn tuples into lists, so compare like with like.
    differ = [
        (m, key)
        for m in models
        for key in sorted(set(reference[m]) | set(new[m]))
        if json.loads(json.dumps(reference[m].get(key))) != json.loads(json.dumps(new[m].get(key)))
    ]
    print(f"\n{len(differ)} of the statistics differ in any way.")
    for m, key in differ:
        print(f"- {m} {key}: {reference[m].get(key)} → {new[m].get(key)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("models", help="a directory of hydrogen-free Fv models")
    parser.add_argument("--baseline", help="another TAP source tree to compare")
    parser.add_argument("--psa", action="store_true", help="compare with `psa` per residue")
    parser.add_argument("--compute-only", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()

    if args.compute_only:
        print(json.dumps(compute(args.models)))
        return

    if args.psa:
        compare_residues(args.models)
    if args.baseline:
        report(f"`{args.baseline}`", baseline(args.baseline, args.models), compute(args.models))


if __name__ == "__main__":
    main()
