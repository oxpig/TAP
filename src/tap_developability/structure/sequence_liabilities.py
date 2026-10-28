"""Sequence liabilities, found with antibody-utils, in ABDB's output format.

TAP's modelling details, and the SAbPred viewer that reads them, use the format
of ABDB's `get_liabilities`, which this reproduces.
"""

from antibody_utils.liabilities import find_liabilities

from tap_developability.numbering import number_sequence

# The liabilities, in the order of ABDB's `liabilities.csv`.  The viewer colours
# each liability by its index in this list.
LIABILITY_NAMES = (
    "Unpaired Cys (C)",
    "N-linked glycosylation (NXS/T X not P)",
    "Met oxidation (M)",
    "Trp oxidation (W)",
    "Asn deamidation (NG NS NT)",
    "Asp isomerisation (DG DS DT DD DH)",
    "Lysine Glycation (KE KD EK ED)",
    "N-terminal glutamate (VH and VL) (E)",
    "Integrin binding (RGD RYD LDV)",
    "CD11c/CD18 binding (GPR)",
    "Fragmentation (DP)",
)
# ABDB listed this liability's pair of matches light chain first.
_LIGHT_FIRST = "N-terminal glutamate (VH and VL) (E)"


def get_liabilities(heavy_sequence, light_sequence, save=False, outfile="sequence_liabilities.csv"):
    """Find the sequence liabilities in a pair of variable domains.

    Args:
        heavy_sequence: The heavy-chain sequence.
        light_sequence: The light-chain sequence.
        save: Whether to write each liability's residues to `outfile`.
        outfile: The CSV file to write.

    Returns:
        A list of the liabilities found, each as `[name, start, end,
        start_position, end_position, chain, index]`, where `start` and `end`
        are the (inclusive) indices of the match in the numbered domain, the
        positions are `[number, insertion]` IMGT positions, and `index` is the
        liability's index in `LIABILITY_NAMES`; and the number of liabilities
        searched for.
    """
    numbered = {
        "H": number_sequence("H", heavy_sequence),
        "L": number_sequence("L", light_sequence),
    }
    liabilities = find_liabilities(numbered["H"], numbered["L"])

    found = []
    for liability in liabilities:
        entry = [
            liability.name,
            liability.start,
            liability.end - 1,
            list(liability.positions[0].to_tuple()),
            list(liability.positions[-1].to_tuple()),
            str(liability.chain),
            LIABILITY_NAMES.index(liability.name),
        ]
        if liability.name == _LIGHT_FIRST and entry[5] == "L":
            found.insert(len(found) - 1, entry)
        else:
            found.append(entry)

    if save:
        with open(outfile, "w") as lfile:
            print(",".join(["chain", "position", "aa", "liability"]), file=lfile)
            for name, start, end, _, _, chain, _ in found:
                domain = numbered[chain]
                for i in range(start, end + 1):
                    position = "%d%s" % domain.positions[i].to_tuple()
                    print(",".join([chain, position, domain.sequence[i], name]), file=lfile)

    return found, len(LIABILITY_NAMES)
