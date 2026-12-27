import itertools
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import pypka
from pypka.constants import KBOLTZ, LOG10, TITRABLETAUTOMERS
from pypka.mc.mc import interaction_rows
from pypka.tautomer import Tautomer
from tests.reference import read_states

PACKAGE = Path(pypka.__file__).resolve().parent
BOX = (40.0, 40.0, 80.0)


def make_tautomer(site=None, **attributes):
    params = dict(slice=0.1, box=BOX, temp=310.0)
    config = SimpleNamespace(pypka_params=params, debug=False)
    tautomer = Tautomer("TY0", site, SimpleNamespace(config=config))
    vars(tautomer).update(attributes)
    return tautomer


@pytest.mark.parametrize("kind, sign", [("a", 1), ("c", -1)])
def test_pkint_from_hand_calculated_energies(kind, sign):
    # Solvation in the molecule and in water, and background, in pK units.
    charged = dict(zip(("esolvationM", "esolvationS", "e_back"), (-5, -9, 2)))
    neutral = dict(zip(("esolvationM", "esolvationS", "e_back"), (-1, -1.5, 0.5)))
    charged, neutral = (
        {name: value * LOG10 for name, value in energies.items()}
        for energies in (charged, neutral)
    )
    site = SimpleNamespace(
        ref_tautomer=SimpleNamespace(**charged), getType=lambda: kind
    )
    tautomer = make_tautomer(site, pKmod=4.0, **neutral)
    tautomer.calcpKint()
    # Desolvating the ion costs (-5 + 1) - (-9 + 1.5) = 3.5, background costs 1.5:
    # both favour the neutral form, so acids go up and bases go down.
    assert tautomer.pKint == pytest.approx(4 + sign * 5)
    assert tautomer.dg == pytest.approx(
        -sign * (4 + sign * 5) * LOG10 * KBOLTZ * 310, rel=1e-6
    )


def test_periodic_images_match_brute_force():
    tautomer = make_tautomer()
    margin = 0.1 * BOX[0]
    for x, y in itertools.product((0.5, 3.9, 4.1, 20.0, 35.9, 36.1, 39.5), repeat=2):
        images = tautomer.add_pbc(x, y, 5.0, BOX[0], 1.7, -0.3, b"-CA")
        expected = {
            (x + i * BOX[0], y + j * BOX[1])
            for i, j in itertools.product((-1, 0, 1), repeat=2)
            if (i or j)
            and -margin < x + i * BOX[0] < BOX[0] + margin
            and -margin < y + j * BOX[1] < BOX[1] + margin
        }
        assert len(images) == len(expected)
        assert {image[:2] for image in images} == expected
        # Images only extend the dielectric, they carry no charge.
        assert {image[2:5] for image in images} <= {(5.0, 1.7, 0.0)}


def test_wrapping_and_minimum_image_distance():
    assert Tautomer.putInsideBox([41, 43, 90], 40, 40) == [1, 3, 90]
    assert Tautomer.putInsideBox([-1, -2, -3], 40, 40) == [39, 38, -3]
    assert Tautomer.putInsideBox([40, 0, 1], 40, 40) == [0, 0, 1]

    rng = np.random.default_rng(7)
    for center, point in rng.random((50, 2, 3)) * BOX:
        tautomer = make_tautomer(SimpleNamespace(getCenterH=lambda: center))
        expected = min(
            sum((point - center + (i * BOX[0], j * BOX[1], 0)) ** 2)
            for i, j in itertools.product((-1, 0, 1), repeat=2)
        )
        assert tautomer.distance_to(point) == pytest.approx(expected)


CHARGE_SETS = [
    (family, sts, residue)
    for family, sts in (
        ("G54A7", "sts"),
        ("G54A7", "sts_cphmd"),
        ("CHARMM36m", "sts"),
        ("CHARMM36m", "sts_cphmd"),
        ("AMBER14SB", "sts"),
    )
    for residue in TITRABLETAUTOMERS
    if (PACKAGE / family / sts / f"{residue}tau1.st").is_file()
]


@pytest.mark.parametrize("family, sts, residue", CHARGE_SETS)
def test_charge_sets_differ_by_one_proton(family, sts, residue):
    folder = PACKAGE / family / sts
    *neutral, (_, charged) = read_states(folder, residue)
    assert len(neutral) == TITRABLETAUTOMERS[residue]
    total = sum(charged.values())
    assert total == pytest.approx(
        1 if residue in ("LYS", "HIS", "NTR") else -1, abs=2e-3
    )
    for pka, charges in neutral:
        assert math.isfinite(pka)
        if residue == "NTR":  # an uncalibrated value is far below this
            assert 7 < pka < 10
        assert charges.keys() == charged.keys()
        assert sum(charges.values()) == pytest.approx(0, abs=2e-3)


@pytest.mark.parametrize("name", ["DataBaseT.crg", "DataBaseT.siz"])
@pytest.mark.parametrize("family", ["G54A7", "CHARMM36m", "AMBER14SB"])
def test_database_values_are_in_the_columns_delphi_reads(family, name):
    start = 10 if name.endswith(".crg") else 9
    lines = (PACKAGE / family / name).read_text().splitlines()
    header = next(i for i, line in enumerate(lines) if line.startswith("atom__"))
    seen = set()
    # DelPhi stops at a comment below the header.
    for line in lines[header + 1 :]:
        atom, residue, value = line.split()
        assert (atom, residue) == (line[:6].strip(), line[6:9].strip())
        assert float(line[start:]) == float(value)
        assert (atom, residue) not in seen, line
        seen.add((atom, residue))


@pytest.mark.parametrize(
    "family, residue", [(f, residue) for f, sts, residue in CHARGE_SETS if sts == "sts"]
)
def test_database_and_tautomer_charges_agree(family, residue):
    if residue in ("SER", "THR"):
        pytest.skip("their states are not in the database")
    database = {}
    for line in (PACKAGE / family / "DataBaseT.crg").read_text().splitlines():
        if not line.startswith(("!", "atom__")):
            atom, name, value = line.split()
            database.setdefault(name, {})[atom] = float(value)
    for i, (_, charges) in enumerate(read_states(PACKAGE / family / "sts", residue)):
        state = database[f"{residue[:2]}{i}"]
        assert {atom: state[atom] for atom in charges} == pytest.approx(
            charges, abs=1.1e-3
        )


def test_threaded_interactions_preserve_row_order():
    import pypka.concurrency as concurrency

    rng = np.random.default_rng(42)
    signs = rng.choice([-1, 1], size=500).astype(np.intc)
    blocks = [(s, rng.random((4, 9)), rng.random((500, 9))) for s in signs[::4]]
    config = SimpleNamespace(pypka_params=SimpleNamespace(ncpus=4, temp=300))
    rows = concurrency._interaction_rows(config, signs, blocks)
    assert len(rows) == len(blocks)
    k = concurrency.KBOLTZ
    for row, (sign, q, phi) in zip(rows, blocks):
        values = np.cumsum(q[:, None, :] * phi, axis=2)[:, :, -1]
        expected = sign * signs * np.abs(values * k * 300) / (k * 300)
        np.testing.assert_array_equal(row, expected)
    with pytest.raises(ValueError, match="atom and target"):
        interaction_rows(signs, k, 300, 1, q, phi[:-1])
