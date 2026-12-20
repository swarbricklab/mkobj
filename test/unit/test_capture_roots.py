"""Per-capture dep-root overrides from the captures sheet (capture_roots.py)."""
import pytest

from capture_roots import dep_root, read_dep_overrides

DEPS = {"cellranger": "data/cellranger/count/predemux", "annotation": "data/cellranger/annotation"}


def write(tmp_path, text):
    p = tmp_path / "captures.csv"
    p.write_text(text)
    return p


def test_plain_sheet_has_no_overrides(tmp_path):
    ov = read_dep_overrides(write(tmp_path, "capture\nA\nB\n"))
    assert ov == {}
    assert dep_root(DEPS, ov, "cellranger", "A") == DEPS["cellranger"]


def test_override_applies_to_its_capture_only(tmp_path):
    ov = read_dep_overrides(write(
        tmp_path,
        "capture,cellranger,annotation\n"
        "A,,\n"
        "B,data/barnyard/count/predemux,data/barnyard/annotation\n",
    ))
    assert dep_root(DEPS, ov, "cellranger", "A") == DEPS["cellranger"]
    assert dep_root(DEPS, ov, "annotation", "A") == DEPS["annotation"]
    assert dep_root(DEPS, ov, "cellranger", "B") == "data/barnyard/count/predemux"
    assert dep_root(DEPS, ov, "annotation", "B") == "data/barnyard/annotation"


def test_one_column_only_and_whitespace(tmp_path):
    ov = read_dep_overrides(write(tmp_path, "capture,cellranger\nA, other/root \nB,\n"))
    assert ov == {"cellranger": {"A": "other/root"}}
    assert dep_root(DEPS, ov, "annotation", "A") == DEPS["annotation"]


def test_other_columns_ignored(tmp_path):
    ov = read_dep_overrides(write(tmp_path, "capture,chip,demux\nA,3p,/x\n"))
    assert ov == {}


def test_unset_dep_without_override_is_empty(tmp_path):
    ov = read_dep_overrides(write(tmp_path, "capture\nA\n"))
    assert dep_root({"cellranger": "r"}, ov, "annotation", "A") == ""


def test_override_without_global_dep(tmp_path):
    ov = read_dep_overrides(write(tmp_path, "capture,annotation\nA,ann\n"))
    assert dep_root({"cellranger": "r"}, ov, "annotation", "A") == "ann"


def test_repeated_identical_rows_ok(tmp_path):
    ov = read_dep_overrides(write(tmp_path, "capture,cellranger\nA,x\nA,x\n"))
    assert ov == {"cellranger": {"A": "x"}}


def test_conflicting_roots_rejected(tmp_path):
    with pytest.raises(ValueError, match="conflicting 'cellranger'"):
        read_dep_overrides(write(tmp_path, "capture,cellranger\nA,x\nA,y\n"))


def test_missing_capture_column_rejected(tmp_path):
    with pytest.raises(ValueError, match="no 'capture' column"):
        read_dep_overrides(write(tmp_path, "id,cellranger\nA,x\n"))
