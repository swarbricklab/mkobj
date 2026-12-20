"""Per-capture overrides of the per-capture dep roots (deps.cellranger, deps.annotation).

deps.cellranger and deps.annotation are roots holding one <capture>/ folder per
capture. The global captures sheet may override either root for single captures
with a column of the same name; a non-empty cell is that capture's root instead.
Pure helpers, imported by workflow/rules/common.smk and unit-tested in
test/unit/test_capture_roots.py.
"""

import pandas as pd

PER_CAPTURE_DEPS = ("cellranger", "annotation")


def read_dep_overrides(captures_csv, keys=PER_CAPTURE_DEPS):
    """{key: {capture: root}} for every non-empty `key` cell of the captures sheet.

    Columns other than `capture` and `keys` are ignored, and a sheet without any
    of `keys` gives {} — the module then behaves exactly as without overrides.
    A capture listed twice with different roots for the same key is an error.
    """
    sheet = pd.read_csv(captures_csv, dtype=str).fillna("")
    if "capture" not in sheet.columns:
        raise ValueError(f"{captures_csv}: no 'capture' column")
    overrides = {}
    for key in keys:
        if key not in sheet.columns:
            continue
        rows = sheet.loc[sheet[key].str.strip() != "", ["capture", key]]
        rows[key] = rows[key].str.strip()
        rows = rows.drop_duplicates()
        dup = rows["capture"][rows["capture"].duplicated()]
        if len(dup):
            raise ValueError(
                f"{captures_csv}: conflicting '{key}' roots for capture(s) "
                f"{sorted(set(dup))}"
            )
        overrides[key] = dict(zip(rows["capture"], rows[key]))
    return overrides


def dep_root(deps, overrides, key, capture):
    """Root of the per-capture dep `key` for `capture`: its override when set,
    else deps[key] ('' when neither is)."""
    return overrides.get(key, {}).get(capture) or deps.get(key, "") or ""

