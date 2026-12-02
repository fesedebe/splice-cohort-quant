"""Config layers merge in order, later winning, and the shipped layers are complete."""

from __future__ import annotations

from pathlib import Path

import pytest

from splice_cohort_quant.config import ConfigError, load_config, overlay_paths, require


def write(p: Path, text: str) -> Path:
    p.write_text(text)
    return p


def test_loads_base_config(tmp_path: Path) -> None:
    c = write(tmp_path / "c.yaml", "fastq_dir: base\nkeep_bams: true\n")
    cfg = load_config(c, local=tmp_path / "absent.yaml")
    assert cfg["fastq_dir"] == "base" and cfg["keep_bams"] is True
    assert "_overlays" not in cfg


def test_overlay_overrides_and_is_recorded(tmp_path: Path) -> None:
    c = write(tmp_path / "c.yaml", "fastq_dir: base\nkeep_bams: true\n")
    lo = write(tmp_path / "run.yaml", "fastq_dir: /cluster/fastq\n")
    cfg = load_config(c, local=lo)
    assert cfg["fastq_dir"] == "/cluster/fastq"
    assert cfg["keep_bams"] is True
    assert cfg["_overlays"] == [str(lo)]


def test_overlays_apply_in_order_reference_then_dataset(tmp_path: Path) -> None:
    c = write(tmp_path / "c.yaml", "as_min_psi: 0.05\ngtf: none\nfastq_dir: none\n")
    ref = write(tmp_path / "ref.yaml", "gtf: annotation.gtf\nmito_contig: chrM\n")
    run = write(tmp_path / "run.yaml", "fastq_dir: /cluster/fastq\n")
    cfg = load_config(c, local=[ref, run])
    assert cfg["gtf"] == "annotation.gtf"
    assert cfg["mito_contig"] == "chrM"
    assert cfg["fastq_dir"] == "/cluster/fastq"
    assert cfg["as_min_psi"] == 0.05
    assert cfg["_overlays"] == [str(ref), str(run)]


def test_the_last_overlay_wins_a_clash(tmp_path: Path) -> None:
    c = write(tmp_path / "c.yaml", "as_min_psi: 0.05\n")
    a = write(tmp_path / "a.yaml", "as_min_psi: 0.10\n")
    b = write(tmp_path / "b.yaml", "as_min_psi: 0.20\n")
    assert load_config(c, local=[a, b])["as_min_psi"] == 0.20


def test_missing_config_is_an_error(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="not found"):
        load_config(tmp_path / "nope.yaml", local=None)


def test_overlay_paths_follow_run_and_ref(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("RUN", raising=False)
    monkeypatch.delenv("REF", raising=False)
    assert overlay_paths() == ()
    monkeypatch.setenv("REF", "myref")
    monkeypatch.setenv("RUN", "mydata")
    assert overlay_paths() == (Path("config/refs/myref.yaml"), Path("config/runs/mydata.yaml"))


def test_require_rejects_null(tmp_path: Path) -> None:
    cfg = load_config(write(tmp_path / "c.yaml", "strandedness: null\n"), local=None)
    with pytest.raises(ConfigError, match="null and has no default"):
        require(cfg, "strandedness")
    with pytest.raises(ConfigError, match="absent"):
        require(cfg, "rmats_read_length")


def test_require_returns_set_value(tmp_path: Path) -> None:
    cfg = load_config(write(tmp_path / "c.yaml", "strandedness: unstranded\n"), local=None)
    assert require(cfg, "strandedness") == "unstranded"


def test_defaults_hold_no_run_identity() -> None:
    cfg = load_config("config/config.yaml", local=None)
    assert cfg["rmats_counting"] == "JC"
    assert cfg["as_min_sample_frac"] == 0.5
    for key in ("fastq_dir", "samplesheet", "gtf", "genome_fasta", "star_index",
                "annotation_bed12", "star_sjdb_overhang", "mito_contig"):
        assert key not in cfg, key
    for key in ("strandedness", "rmats_read_length"):
        assert cfg[key] is None, key


def test_reference_example_supplies_every_reference_key() -> None:
    cfg = load_config("config/config.yaml", local="config/ref.example.yaml")
    for key in ("genome_fasta", "gtf", "annotation_bed12", "star_index",
                "star_sjdb_overhang", "mito_contig"):
        assert cfg.get(key), f"ref.example.yaml is missing {key}"
