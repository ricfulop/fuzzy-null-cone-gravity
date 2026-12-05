import pytest

from export_phase_blocks import export
from reproduce import read_json


def test_bin_and_catch_all_moments():
    output = export(read_json("phase_block_fixture.json"))
    first, second = output["blocks"]
    for block in (first, second):
        assert sum(row["count"] for row in block["bins"]) + block["catch_all"]["count"] == block["sample_count"]
    assert [row["count"] for row in first["bins"]] == [1, 1, 1]
    assert [row["phase_real_sum"] for row in first["bins"]] == pytest.approx([-1, 0, 1])
    assert [row["phase_imag_sum"] for row in first["bins"]] == pytest.approx([0, -1, 0])
    assert first["catch_all"]["phase_imag_sum"] == pytest.approx(1)
    assert [row["count"] for row in second["bins"]] == [0, 0, 1]
    assert second["catch_all"]["phase_real_sum"] == pytest.approx(1)
    for field in ("adjacent_mass_ratio_intervals", "conditional_cosine_intervals", "catch_all_mass_upper_bound"):
        assert output[field] is None


def test_non_direct_or_unwrapped_data_rejected():
    source = read_json("phase_block_fixture.json")
    source["sampling_measure"] = "tilted_window"
    with pytest.raises(ValueError, match="direct phase-quenched"):
        export(source)
    source["sampling_measure"] = "phase_quenched"
    source["blocks"][0]["samples"][0]["phase_radians"] = 7.0
    with pytest.raises(ValueError, match="lies outside"):
        export(source)


def test_reversed_edges_and_duplicate_blocks_rejected():
    source = read_json("phase_block_fixture.json")
    source["phase_bin_edges_radians"].reverse()
    with pytest.raises(ValueError, match="increasing"):
        export(source)
    source["phase_bin_edges_radians"].reverse()
    source["blocks"].append(source["blocks"][0])
    with pytest.raises(ValueError, match="Duplicate"):
        export(source)


def test_frozen_export_and_headline_tamper():
    assert export(read_json("phase_block_fixture.json")) == read_json("phase_block_export.json")
    source = read_json("phase_block_fixture.json")
    source["blocks"][0]["samples"][0]["phase_radians"] = 0.0
    assert export(source) != read_json("phase_block_export.json")
