"""The physical ordering and DC via spans must survive file-format changes."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest
from jsonschema import Draft202012Validator
from pydantic import ValidationError

from pcbphys.cli import main
from pcbphys.contract import digest
from pcbphys.evaluate import solve_file
from pcbphys.geometry import prepare
from pcbphys.kicad import _copper_layers, _layer_names, read_kicad
from pcbphys.report_schema import report_schema
from pcbphys.schema import Job, load_job
from pcbphys.stackup import StackError, inspect_board, parse_root, parse_stackup

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples/multilayer"
BOARDS = EX / "boards"


def board(n):
    return BOARDS / f"supply-{n}.kicad_pcb"


def stack_after(before, after):
    data = board(6).read_text(encoding="utf8")
    assert before in data
    return parse_stackup(parse_root(data.replace(before, after, 1).encode()))


@pytest.mark.parametrize(
    ("n", "z"), [(4, [0, 0.235, 0.47, 1.565]), (6, [0, 0.195, 0.41, 0.745, 1.37, 1.565])]
)
def test_centres_faces_hashes_and_reproducible_units(n, z, tmp_path):
    src = board(n)
    stack = inspect_board(src)
    assert stack["copper_count"] == n
    assert [r["z_mm"] for r in stack["layers"]] == z
    assert all(r["thickness_um"] == 35 for r in stack["layers"])
    assert stack["face_to_face_mm"] == stack["nominal_mm"] == 1.6
    assert stack["board_sha256"] == sha256(src.read_bytes()).hexdigest()
    out = tmp_path / "stack.json"
    assert main(["stackup", str(src), "-o", str(out)]) == 0
    assert stack == json.loads(out.read_bytes())
    stamp = stack.pop("result_sha256")
    assert stamp == digest(stack)


def test_no_overwrite(tmp_path, capsys):
    src = tmp_path / "own.kicad_pcb"
    src.write_bytes(board(4).read_bytes())
    assert main(["stackup", str(src), "-o", str(src)]) == 2
    assert json.loads(capsys.readouterr().err)["format"] == "pcbphys.stackup.error/1"
    assert src.read_bytes() == board(4).read_bytes()


@pytest.mark.parametrize("n", [2, 4, 6, 8, 12, 16, 32])
def test_new_layer_ids_do_not_determine_physical_order(n):
    names = ["F.Cu", *(f"In{j}.Cu" for j in range(1, n - 1)), "B.Cu"]
    ids = [0, *(2 * j + 2 for j in range(1, n - 1)), 2]
    layers = " ".join(f'({i} "{name}" signal)' for i, name in zip(ids, names, strict=True))
    separators = ' (layer "dielectric" (type "core") (thickness 0.1 locked) (epsilon_r 4)) '
    table = separators.join(f'(layer "{name}" (type "copper") (thickness .018))' for name in names)
    root = parse_root(f"(kicad_pcb (layers {layers}) (setup (stackup {table})))".encode())
    assert _layer_names(root) == names
    stack = parse_stackup(root)
    assert stack["copper_count"] == n and len(stack["gaps"]) == n - 1
    assert stack["layers"][-1]["z_mm"] == pytest.approx(0.118 * (n - 1))
    assert _copper_layers(["pad", ["layers", "*.Cu", "*.Mask"]], names) == names
    assert _copper_layers(["pad", ["layers", "F&B.Cu"]], names) == ["F.Cu", "B.Cu"]


@pytest.mark.parametrize(
    "text",
    [
        "(0 F.Cu signal) (1 In1.Cu signal) (31 B.Cu signal)",
        '(0 "F.Cu" signal) (4 "In2.Cu" signal) (6 "In1.Cu" signal) (2 "B.Cu" signal)',
        '(0 "F.Cu" signal) (0 "B.Cu" signal)',
    ],
)
def test_invalid_layer_table(text):
    with pytest.raises(ValueError):
        _layer_names(parse_root(f"(kicad_pcb (layers {text}))".encode()))


@pytest.mark.parametrize(
    ("before", "after", "reason"),
    [
        ("(thickness 1.6)", "(thickness 1.62)", "stackup_thickness"),
        ("(stackup", "(other", "missing_stackup"),
        ('(type "core") (thickness 0.18)', '(type "core")', "missing_stackup"),
        ('(layer "In3.Cu"', '(layer "In4.Cu"', "ambiguous_stackup"),
        ('(type "prepreg")', '(type "unmodelled")', "ambiguous_stackup"),
        ('(type "copper")', '(type "core")', "ambiguous_stackup"),
    ],
)
def test_no_default_when_layer_definition_unclear(before, after, reason):
    with pytest.raises(StackError) as e:
        stack_after(before, after)
    assert e.value.code == reason


@pytest.mark.parametrize("divider", ["addsublayer", "(addsublayer)"])
def test_multiple_plies_and_dielectric_order(divider):
    s = stack_after(
        '(thickness 0.18) (material "FR4") (epsilon_r 3.7)',
        f'(thickness 0.12) (material "A") (epsilon_r 4.4) {divider} (thickness 0.06 locked) (material "B") (epsilon_r 3.9)',
    )
    g = s["gaps"][1]
    assert g["height_mm"] == pytest.approx(0.18)
    assert [p["material"] for p in g["plies"]] == ["A", "B"]
    assert [p["er"] for p in g["plies"]] == [4.4, 3.9]
    assert s["layers"][2]["z_mm"] == 0.41


def test_mask_exclusion_and_missing_er():
    s = stack_after(
        '(layer "F.Cu"', '(layer "F.Mask" (type "Top Solder Mask") (thickness 0.01)) (layer "F.Cu"'
    )
    assert s["face_to_face_mm"] == 1.6 and s["warnings"]
    m = stack_after("(epsilon_r 3.7)", "")
    assert m["gaps"][1]["plies"][0]["er"] is None and m["warnings"]


@pytest.mark.parametrize("n", [4, 6])
def test_kicad_geometry_matches_explicit_copper_dimensions(n):
    job = load_job(EX / f"supply-{n}.json")
    auto = prepare(job, EX)
    raw = job.model_dump()
    raw["layers"] = inspect_board(board(n))["layers"]
    explicit = prepare(Job.model_validate(raw), EX)
    assert explicit.job == auto.job
    assert auto.hashes["input_sha256"] != explicit.hashes["input_sha256"]
    assert auto.hashes["geometry_sha256"] == explicit.hashes["geometry_sha256"]
    assert len(auto.job.vias) == 2
    for via in auto.job.vias:
        assert via.layers == ["F.Cu", "B.Cu"]
    assert [layer.id for layer in auto.job.layers] == [x["id"] for x in raw["layers"]]
    with pytest.raises(ValueError, match="order mismatch"):
        read_kicad(board(n), layers=["F.Cu", "B.Cu"], plating_um=20)


def test_no_inferred_layer_for_explicit_dc():
    data = json.loads((ROOT / "examples/strip.json").read_bytes())
    data["layers"] = "from_board"
    with pytest.raises(ValidationError, match="KiCad"):
        Job.model_validate(data)
    task = load_job(EX / "supply-6.json")
    task.contacts[-1].layer = "In9.Cu"
    with pytest.raises(ValueError, match="Unknown layer"):
        prepare(task, EX)


@pytest.mark.parametrize("n", [4, 6])
@pytest.mark.parametrize("shell", [False, True])
def test_tapped_multilayer_dc_conservation(n, shell):
    r = solve_file(EX / (f"supply-{n}" + ("-shell" if shell else "") + ".json")).report
    Draft202012Validator(report_schema()).validate(r)
    assert r["status"] == "ok"
    assert r["hardware_validation"] == "not_established"
    assert len(r["specification"]["layers"]) == n
    assert len(r["links"]) == 2 * (n - 1)
    z = np.array(r["z_ohm"])
    assert np.linalg.eigvalsh(z).min() > 0
    np.testing.assert_allclose(z, z.T, atol=1e-12)
    assert 0.004 < z[0, 0] < 0.006
    amps = np.array([1.0, *([0.1] * (n - 2))])
    case = r["cases"][-1]
    assert case["dissipated_w"] == pytest.approx(float(amps @ z @ amps), rel=1e-8)
    layers = [v["id"] for v in r["specification"]["layers"]]
    for i in range(n - 1):
        posts = [p for p in r["links"] if p["layers"] == layers[i : i + 2]]
        assert len(posts) == 2
        assert all(p["model"] == ("shell" if shell else "axial") for p in posts)
        current = sum(np.dot(p["a_per_a"], amps) for p in posts)
        assert current == pytest.approx(1 + 0.1 * (n - 2 - i), abs=1e-8)
