# -*- coding: utf-8 -*-
"""Guards for the 57I validation metric.

Two defects made the published 0.48 A figure unable to detect its own failure:
an atom correspondence taken from file position, and a Kabsch fit over a core
that AutoDock Vina holds rigid. These tests pin both fixes. None of them needs
the crystal structures or AutoDock Vina.
"""
import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

SCRIPT = (Path(__file__).resolve().parents[1]
          / "scripts" / "validation" / "compute_57i_pyranose_rmsd.py")


def _load():
    spec = importlib.util.spec_from_file_location("compute_57i", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _idealised_pyranose():
    """A chair in PDBQT ROOT order: ring oxygen at index 1, as Meeko writes it.

    Exocyclic atoms place the two markers the correspondence relies on: an
    oxygen on the anomeric carbon (ring index 0) and a carbon on C5 (ring
    index 2, which is where the reversed traversal puts C5).
    """
    ring, elements = [], []
    for i in range(6):
        ang = math.radians(60 * i)
        ring.append([1.46 * math.cos(ang), 1.46 * math.sin(ang),
                     0.25 * (-1) ** i])
        elements.append("O" if i == 1 else "C")
    ring = np.array(ring)
    # O1 on the anomeric carbon, C6 on C5, each pushed out radially.
    exo = np.array([ring[0] * 1.95, ring[2] * 1.95])
    return ring, elements, exo, ["O", "C"]


def test_ring_correspondence_reverses_the_file_order_traversal():
    mod = _load()
    ring, el, exo, exo_el = _idealised_pyranose()
    order = mod.ring_correspondence(ring, el, exo, exo_el)
    assert order == [0, 5, 4, 3, 2, 1], (
        "C1 is index 0 but the ring is then traversed backwards; the file-order "
        f"pairing [0,1,2,3,4,5] is the defect. Got {order}"
    )


def test_ring_correspondence_puts_the_ring_oxygen_at_O5():
    mod = _load()
    ring, el, exo, exo_el = _idealised_pyranose()
    order = mod.ring_correspondence(ring, el, exo, exo_el)
    assert el[order[mod.RING_ATOMS.index("O5")]] == "O"
    assert all(el[order[mod.RING_ATOMS.index(n)]] == "C"
               for n in ("C1", "C2", "C3", "C4", "C5"))


def test_ring_correspondence_refuses_an_open_chain():
    mod = _load()
    chain = np.array([[1.54 * i, 0.0, 0.0] for i in range(6)])
    assert mod.ring_correspondence(chain, ["C"] * 6, np.zeros((0, 3)), []) is None


def test_ring_correspondence_refuses_a_ring_without_a_single_oxygen():
    mod = _load()
    ring, el, exo, exo_el = _idealised_pyranose()
    assert mod.ring_correspondence(ring, ["C"] * 6, exo, exo_el) is None


def test_kabsch_over_a_rigid_core_cannot_see_placement():
    """The mechanism behind the withdrawn figure, as a unit test.

    A rigid body moved anywhere in the receptor gives the same Kabsch RMSD
    against a fixed reference, while the in-place RMSD tracks the move. This is
    why the published metric returned one value for every pose.
    """
    mod = _load()
    rng = np.random.default_rng(2026)
    reference = rng.normal(size=(6, 3))
    pose = reference + rng.normal(scale=0.05, size=(6, 3))

    theta = 0.7
    rot = np.array([[math.cos(theta), -math.sin(theta), 0.0],
                    [math.sin(theta), math.cos(theta), 0.0],
                    [0.0, 0.0, 1.0]])
    moved = pose @ rot.T + np.array([12.0, -4.0, 7.0])

    assert mod.kabsch_rmsd(reference, pose) == pytest.approx(
        mod.kabsch_rmsd(reference, moved), abs=1e-9)
    assert mod.in_place_rmsd(reference, moved) > 10.0


def test_script_no_longer_pairs_atoms_by_file_position():
    source = SCRIPT.read_text(encoding="utf-8")
    body = source.split('"""', 2)[-1]
    # The call site, not the definition: "ring_correspondence(" alone matches
    # the def line and would pass even if the call were replaced.
    assert "order = ring_correspondence(" in body, (
        "the connectivity-derived correspondence is no longer called")
    assert "docked[:len(RING_ATOMS)]" not in body, (
        "file-order atom pairing has been reintroduced")
    for literal in ("order = list(range(", "order = range(",
                    "order = [0, 1, 2, 3, 4, 5]", "order = [0,1,2,3,4,5]"):
        assert literal not in body, (
            f"the ring correspondence is hard-coded to file order ({literal})")


def test_script_no_longer_gates_on_the_withdrawn_manuscript_value():
    body = SCRIPT.read_text(encoding="utf-8").split('"""', 2)[-1]
    for token in ("MANUSCRIPT_RMSD", "TOLERANCE"):
        assert token not in body, (
            f"{token} is back: exiting 0 when a pose-independent quantity "
            f"matches 0.48 A is what made this check unable to fail")


def test_autodock_types_are_not_treated_as_element_symbols():
    """'A' is aromatic carbon, 'SA' an accepting sulfur. Mapping everything
    that is not O or N to carbon works for 57I and mistypes other ligands."""
    mod = _load()
    assert mod.AUTODOCK_ELEMENT["A"] == "C"
    assert mod.AUTODOCK_ELEMENT["OA"] == "O"
    assert mod.AUTODOCK_ELEMENT["SA"] == "S"
    assert mod.AUTODOCK_ELEMENT["NA"] == "N"
    for sulfur_or_halogen in ("S", "SA", "F", "CL", "BR", "I"):
        assert mod.AUTODOCK_ELEMENT[sulfur_or_halogen] != "C", (
            f"{sulfur_or_halogen} would be mistyped as carbon, leaving its "
            f"crystal atoms with no same-element partner")


def test_a_lower_bound_below_the_threshold_is_never_reported_as_a_pass():
    """placement_bound understates the true RMSD, so a value under the
    threshold decides nothing. Claiming otherwise would repeat the error this
    script exists to correct."""
    body = SCRIPT.read_text(encoding="utf-8").split('"""', 2)[-1]
    verdict = body.split("VERDICT")[-1]
    assert "INCONCLUSIVE" in verdict, (
        "the sub-threshold branch no longer reports itself as inconclusive")
    for claim in ("is within the", "within the 2.0 A threshold"):
        assert claim not in verdict, (
            f"the verdict claims {claim!r} from a lower bound, which cannot "
            f"establish it")
