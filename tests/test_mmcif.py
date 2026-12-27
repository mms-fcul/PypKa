import pytest

from pypka.clean.mmcif import convert_mmcif, prepare_mmcif, read_model

HEADER = """data_example
loop_
_atom_site.group_PDB
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_atom_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_PDB_model_num
"""
ATOM = "ATOM C C1 . GLY AB 1 CA ALA X 42 B 1.25 -2 3 0.75 11 7\n"


def test_author_ids_models_and_conformers(tmp_path):
    source = tmp_path / "example.mmcif"
    destination = tmp_path / "example.pdb"
    source.write_text(
        HEADER
        + ATOM.replace("C1 .", "C1 B").replace("1.25", "8")
        + ATOM.replace("C1 .", "C1 A")
        + ATOM.replace(" CA ", " CB ").replace("C1 .", "CB B")
        + "ATOM N N . GLY AB 1 N ALA X 42 B 4 5 6 1 12 7\n"
        + "HETATM Zn ZN . ZN Z 9 ? ? ? ? ? 0 1 2 . ? 7\n"
        + ATOM.replace(" 7\n", " 1\n")
    )
    convert_mmcif(source, destination)
    model = read_model(source)
    assert [atom.name for atom in model["X"][0]] == ["CA", "N"]
    assert model["X"][0][0].pos.x == 1.25
    ca, nitrogen, zinc, end = destination.read_text().splitlines()
    assert len(ca) == 80
    assert ca[:27] == "ATOM      1  CA  ALA X  42B"
    assert ca[30:66] == "   1.250  -2.000   3.000  0.75 11.00"
    assert nitrogen[12:16] == " N  "
    assert zinc[:27] == "HETATM    3 ZN    ZN Z   9 "
    assert zinc[54:66] == "  1.00  0.00"
    assert zinc[76:78] == "Zn"
    assert end == "END"


@pytest.mark.parametrize(
    "old,new,error",
    [
        (" X ", " XY ", "chain ID"),
        (" 42 ", " 10000 ", "residue number"),
        (" B ", " BC ", "insertion code"),
        (" CA ", " ABCDE ", "atom name"),
        (" ALA ", " LONG ", "residue name"),
        ("1.25", "10000", "cartn_x"),
        ("1.25", "nan", "cartn_x"),
    ],
)
def test_unrepresentable_values(tmp_path, old, new, error):
    source = tmp_path / "example.cif"
    destination = tmp_path / "example.pdb"
    source.write_text(HEADER + ATOM.replace(old, new))
    with pytest.raises(ValueError, match=error):
        convert_mmcif(source, destination)
    assert not destination.exists()


@pytest.mark.parametrize("second", [ATOM, ATOM.replace("AB 1 CA", "AB 2 CB")])
def test_colliding_ids(tmp_path, second):
    source = tmp_path / "example.cif"
    source.write_text(HEADER + ATOM + second)
    with pytest.raises(ValueError, match="collision"):
        convert_mmcif(source, tmp_path / "example.pdb")


def test_missing_coordinates(tmp_path):
    source = tmp_path / "example.cif"
    source.write_text("data_example\n_entry.id EXAMPLE\n")
    with pytest.raises(ValueError, match="atom_site"):
        convert_mmcif(source, tmp_path / "example.pdb")


def test_local_ids_reserve_existing_chains_and_numbers(tmp_path):
    source = tmp_path / "aliases.cif"
    source.write_text(
        HEADER
        + ATOM.replace(" X 42 B ", " long 10000 ? ")
        + ATOM.replace(" X 42 B ", " long 1 ? ")
        + ATOM.replace(" X 42 B ", " a 1 ? ")
    )
    report = {}
    destination = tmp_path / "input.pdb"
    numbers = prepare_mmcif(source, destination, report)
    alias = report["chain_aliases"]["long"]
    assert alias != "a"
    assert numbers == {alias: {2: (10000, "")}}
    assert [(line[21], int(line[22:26])) for line in destination.read_text().splitlines()] == [
        (alias, 2), (alias, 1), ("a", 1)
    ]


def test_quoted_values_and_metadata_block(tmp_path):
    source = tmp_path / "quoted.cif"
    source.write_text(
        "data_metadata\n_entry.id TEST\n"
        + HEADER
        + ATOM.replace(" CA ALA X 42 ", " 'CA' \"ALA\" X ? ")
    )
    destination = tmp_path / "quoted.pdb"
    convert_mmcif(source, destination)
    assert destination.read_text()[:27] == "ATOM      1  CA  ALA X   1B"


@pytest.mark.parametrize(
    "contents, error",
    [
        (HEADER + ATOM.rsplit(" ", 1)[0], "Invalid mmCIF file"),
        (HEADER + ATOM + HEADER.replace("example", "other") + ATOM, "one nonempty"),
    ],
)
def test_invalid_coordinate_tables(tmp_path, contents, error):
    source = tmp_path / "invalid.cif"
    source.write_text(contents)
    destination = tmp_path / "invalid.pdb"
    with pytest.raises(ValueError, match=error):
        convert_mmcif(source, destination)
    assert not destination.exists()
