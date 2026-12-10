from __future__ import annotations

import csv
import gzip
import json
import subprocess
import sys
from pathlib import Path

import build_catalogs
import build_consensus
import catalog_adapter
import normalize_calls
import pytest
import validate_inputs

ROOT = Path(__file__).parents[1]
EXPECTED_IDS = {"KEEP_CHR1", "KEEP_CHR2", "KEEP_OVERLAP"}
READERS = [
    pytest.param(
        lambda path: catalog_adapter.load_manifest(path, {"chr1": 1000, "chr2": 1000})[0],
        id="catalog_adapter",
    ),
    pytest.param(build_catalogs.load, id="build_catalogs"),
    pytest.param(
        lambda path: list(validate_inputs.read_manifest(path)[0].values()),
        id="validate_inputs",
    ),
    pytest.param(
        lambda path: list(normalize_calls.load_manifest(path)[0].values()),
        id="normalize_calls",
    ),
    pytest.param(
        lambda path: list(build_consensus.load_manifest(path)[0].values()),
        id="build_consensus",
    ),
]


@pytest.fixture
def manifest(tmp_path: Path) -> Path:
    path = tmp_path / "loci.tsv"
    path.write_text(
        "locus_id\tchr\tstart\tend\tcoordinate_system\treference_build\tprimary_motif\n"
        "SHARED_A\tchr1\t10\t16\t0-based-half-open\ttest-build\tCAG\n"
        "KEEP_CHR2\tchr2\t10\t16\t0-based-half-open\ttest-build\tCAG\n"
        "KEEP_CHR1\tchr1\t100\t130\t0-based-half-open\ttest-build\tCAG\n"
        "SHARED_B\tchr1\t010\t19\t0-based-half-open\ttest-build\tCGG\n"
        "KEEP_OVERLAP\tchr1\t11\t17\t0-based-half-open\ttest-build\tCGG\n"
        "SHARED_C\tchr1\t10\t16\t0-based-half-open\ttest-build\tCAG\n"
    )
    return path


@pytest.mark.parametrize("reader", READERS)
def test_readers_exclude_every_row_with_a_shared_start(manifest: Path, reader) -> None:
    rows = reader(manifest)
    assert {row["locus_id"] for row in rows} == EXPECTED_IDS
    assert len(rows) == 3


@pytest.mark.parametrize("reader", READERS)
def test_readers_fail_when_every_start_is_shared(manifest: Path, reader) -> None:
    lines = manifest.read_text().splitlines()
    manifest.write_text("\n".join([lines[0], lines[1], lines[-1]]) + "\n")
    with pytest.raises(ValueError, match="unique chromosome/start"):
        reader(manifest)


@pytest.mark.parametrize("shared_starts", [True, False])
def test_adapter_preserves_omitted_source_rows(
    manifest: Path, tmp_path: Path, shared_starts: bool,
) -> None:
    with manifest.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = [*reader.fieldnames, "longtr_id", "annotation"]
        source_rows = list(reader)
    if not shared_starts:
        source_rows = [row for row in source_rows if row["locus_id"] in EXPECTED_IDS]
    for row in source_rows:
        row["longtr_id"] = f"LONG_{row['locus_id']}"
        row["annotation"] = ' original annotation\twith "quotes" and a\nnewline '
    if shared_starts:
        source_rows[0]["locus_id"] = " SHARED_A "
    with manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(source_rows)

    fai = tmp_path / "reference.fa.fai"
    fai.write_text("chr1\t1000\t0\t0\t0\nchr2\t1000\t0\t0\t0\n")
    catalogs = tmp_path / "catalogs"
    assert catalog_adapter.main([
        "--locus-manifest", str(manifest), "--reference-fai", str(fai),
        "--callers", "strdust", "--output-dir", str(catalogs),
    ]) == 0

    with (catalogs / "omitted_duplicates.tsv").open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert reader.fieldnames == fields
        omitted = list(reader)
    expected = [row for row in source_rows if row["locus_id"].strip() not in EXPECTED_IDS]
    assert omitted == expected
    assert len(omitted) == (3 if shared_starts else 0)
    if shared_starts:
        assert omitted[1]["start"] == "010"


def test_filtered_catalogs_mapping_normalization_and_consensus_agree(
    manifest: Path, tmp_path: Path,
) -> None:
    pysam = pytest.importorskip("pysam")
    fai = tmp_path / "reference.fa.fai"
    fai.write_text("chr1\t1000\t0\t0\t0\nchr2\t1000\t0\t0\t0\n")
    catalogs = tmp_path / "catalogs"
    assert catalog_adapter.main([
        "--locus-manifest", str(manifest), "--reference-fai", str(fai),
        "--callers", "all", "--output-dir", str(catalogs),
    ]) == 0

    report = json.loads((catalogs / "catalog_adaptation_report.json").read_text())
    assert report["locus_count"] == 3
    loci, _ = validate_inputs.read_manifest(manifest)
    for caller in catalog_adapter.CALLERS:
        assert report["outputs"][caller]["locus_count"] == 3
        records = validate_inputs.catalog_records(
            caller, catalogs / catalog_adapter.target_name(caller), loci,
        )
        assert {row["canonical_locus_id"] for row in records} == EXPECTED_IDS
        assert len(records) == 3
    with pysam.TabixFile(str(catalogs / "atarva.bed.gz")) as indexed:
        assert len(list(indexed.fetch())) == 3
    with (catalogs / "catalog_locus_mapping.tsv").open(newline="") as handle:
        mappings = list(csv.DictReader(handle, delimiter="\t"))
    assert len(mappings) == 18
    assert {row["canonical_locus_id"] for row in mappings} == EXPECTED_IDS

    normalized = tmp_path / "normalized.tsv.gz"
    subprocess.run([
        sys.executable, str(ROOT / "bin/normalize_calls.py"),
        "--caller", "strdust", "--sample-id", "S1", "--platform", "ont",
        "--vcf", str(ROOT / "tests/fixtures/strdust.vcf"),
        "--source-vcf", "native.vcf", "--locus-manifest", str(manifest),
        "--output", str(normalized), "--versions", str(tmp_path / "versions.yml"),
    ], check=True)
    with gzip.open(normalized, "rt") as handle:
        row, = csv.DictReader(handle, delimiter="\t")
    assert row["canonical_locus_id"] == "KEEP_CHR1"

    samples = tmp_path / "samples.csv"
    samples.write_text("sample_id,platform,alignment,alignment_index\nS1,ont,a.bam,a.bam.bai\n")
    consensus = tmp_path / "consensus"
    subprocess.run([
        sys.executable, str(ROOT / "bin/build_consensus.py"),
        "--normalized-files", str(normalized), "--locus-manifest", str(manifest),
        "--samplesheet", str(samples), "--config", str(ROOT / "configs/consensus.yml"),
        "--callers", "strdust", "--output-dir", str(consensus),
    ], check=True)
    for name in ("consensus.tsv.gz", "caller_matrix.tsv.gz", "locus_summary.tsv.gz"):
        with gzip.open(consensus / name, "rt") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert {row["canonical_locus_id"] for row in rows} == EXPECTED_IDS
        assert len(rows) == 3
    vcf_ids = {
        line.split("\t")[2]
        for line in (consensus / "consensus.vcf").read_text().splitlines()
        if not line.startswith("#")
    }
    assert vcf_ids == EXPECTED_IDS


def test_adapter_leaves_no_output_when_all_starts_are_shared(
    manifest: Path, tmp_path: Path, capsys,
) -> None:
    lines = manifest.read_text().splitlines()
    manifest.write_text("\n".join([lines[0], lines[1], lines[-1]]) + "\n")
    fai = tmp_path / "reference.fa.fai"
    fai.write_text("chr1\t1000\t0\t0\t0\n")
    output = tmp_path / "catalogs"
    assert catalog_adapter.main([
        "--locus-manifest", str(manifest), "--reference-fai", str(fai),
        "--callers", "all", "--output-dir", str(output),
    ]) == 2
    assert "unique chromosome/start" in capsys.readouterr().err
    assert not output.exists()
