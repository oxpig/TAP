"""Number antibody sequences with ANARCI, for use with antibody-utils.

TAP numbers sequences with ANARCI, as ABodyBuilder2 does, rather than with the
ANARCII language model that antibody-utils uses by default.  This module wraps
ANARCI's output in antibody-utils' `NumberedSequence`.
"""

from anarci import run_anarci
from antibody_utils.numbering import NumberedSequence, NumberingError, Position, Scheme

# Some of ANARCI's other species' HMMs can throw off the numbering, and TAP is
# not designed for nanobodies.
ALLOWED_SPECIES = ["human", "mouse"]


def number_sequence(name, sequence, ncpu=1):
    """Number a sequence's first variable domain in IMGT with ANARCI.

    Args:
        name: The name of the sequence.
        sequence: The amino-acid sequence.
        ncpu: The number of CPUs for ANARCI to use.

    Returns:
        The numbered domain, as a `NumberedSequence`.

    Raises:
        NumberingError: If ANARCI finds no variable domain.
    """
    _, numbered, details, _ = run_anarci(
        [(name, sequence)],
        scheme="imgt",
        assign_germline=True,
        allowed_species=ALLOWED_SPECIES,
        ncpu=ncpu,
    )
    if numbered[0] is None:
        raise NumberingError(f"ANARCI could not number {name!r}")
    numbering, start, end = numbered[0][0]
    residues = [(position, residue) for position, residue in numbering if residue != "-"]
    return NumberedSequence(
        name=name,
        chain_type=details[0][0]["chain_type"],
        scheme=Scheme.IMGT,
        positions=tuple(Position(*position) for position, _ in residues),
        sequence="".join(residue for _, residue in residues),
        score=float(details[0][0]["bitscore"]),
        start=start,
        end=end + 1,
    )
