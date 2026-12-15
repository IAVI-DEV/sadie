"""
 Working directly with reference functions to create custom or trimmed databases. Also tests G3 intereaction
"""

import glob
import io
import os
import sys
from pathlib import Path
from typing import List

import pandas as pd
import pytest
import yaml
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from click.testing import CliRunner
from pydantic import ValidationError

from sadie import app
from sadie.reference.models import GeneEntries, GeneEntry
from sadie.reference.reference import G3Error, Reference, References
from sadie.reference.util import write_out_fasta
from sadie.reference.yaml import YamlRef
from tests.conftest import SadieFixture


def test_yaml(tmp_path_factory: pytest.TempPathFactory, fixture_setup: SadieFixture) -> None:
    # load the default yaml file
    yaml_object = YamlRef()
    # Core species must be present (OGRDB update added many more species)
    core_species = {"clk", "dog", "human", "mouse", "rabbit", "se09", "rat", "macaque"}
    assert core_species.issubset(yaml_object.get_names())
    raw = yaml.safe_load(Path(yaml_object.ref_path).read_text())
    assert len(yaml_object.get_genes("human", "imgt", "human")) == len(raw["human"]["imgt"]["human"])
    v_genes: List[str] = yaml_object.get_gene_segment("human", "imgt", "human", "V")
    assert all([x[3] == "V" for x in v_genes])
    assert isinstance(yaml_object.get_yaml_as_dataframe(), pd.DataFrame)
    assert yaml_object.__repr__()
    assert core_species.issubset(set([i for i in yaml_object]))
    assert yaml_object["human"]
    assert len(yaml_object) == len(
        {(n, sp, g) for n, srcs in raw.items() for s in srcs.values() for sp, gs in s.items() for g in gs}
    )

    with pytest.raises(ValueError):
        YamlRef(fixture_setup.get_duplicated_yaml())
    # Cross-provider duplicates load without error; self.yaml is NOT modified here.
    # Sequence-aware deduplication is deferred to Reference.add_genes / References.from_yaml.
    deduped = YamlRef(fixture_setup.get_duplicated_diff_source_yaml())
    assert deduped.get_names() == {"clk"}
    # Both provider gene lists must still be intact in self.yaml (no names stripped)
    assert len(deduped.yaml["clk"]["custom"]["human"]) == len(deduped.yaml["clk"]["imgt"]["human"])


def test_generated_reference_is_in_memory_without_output_path(tmp_path, monkeypatch):
    from sadie.reference.generate import generate_reference_yaml

    monkeypatch.chdir(tmp_path)
    curated = Path(YamlRef().ref_path).read_bytes()
    Path("reference.yml").write_bytes(curated)
    config = generate_reference_yaml()
    assert Path("reference.yml").read_bytes() == curated
    assert not Path("reference_auto.yml").exists()
    assert list(config["human"]) == ["ogrdb", "vdjbase", "imgt"]


@pytest.mark.parametrize("species", ["human", "mouse", "macaque"])
def test_yaml_ogrdb_matches_provider(species: str) -> None:
    from sadie.reference.generate import _get_all_alleles_for_provider

    auto_path = Path(YamlRef().ref_path).with_name("reference_auto.yml")
    listed = yaml.safe_load(auto_path.read_text())[species]["ogrdb"][species]
    assert sorted(listed) == _get_all_alleles_for_provider("ogrdb", species)


def test_check_models(fixture_setup: SadieFixture) -> None:
    """Coverage for all models including validations exceptions for bonehead entries"""
    entry = {"species": "human", "gene": "IGHV3-10*01", "source": "custom"}
    GeneEntry(**entry)
    GeneEntries(species="human", genes=["IGHV1-68*01", "IGHV1-69*01"], source="custom")
    with pytest.raises(ValidationError):
        # bad third postion
        entry = {"species": "human", "gene": "IGHZ3-10*01", "source": "custom"}
        GeneEntry(**entry)
    with pytest.raises(ValidationError):
        # don't call it a database
        entry = {"species": "human", "gene": "IGHV1-69*01", "database": "custom"}
        GeneEntry(**entry)
    with pytest.raises(ValidationError):
        # Bad database
        entry = {"species": "human", "gene": "IGHZ3-10*01", "database": "jordan_personal_stash"}
        GeneEntry(**entry)


def test_util_methods(tmp_path_factory: pytest.TempPathFactory) -> None:
    seq = "AAAAA"
    file = tmp_path_factory.mktemp("test_private_methods").joinpath("test.fasta")
    write_out_fasta([SeqRecord(Seq(seq), id="test", name="test")], file)


def test_check_default_reference_df(fixture_setup: SadieFixture) -> None:
    """Test if we have default reference"""
    ref_api = References()
    df = ref_api.get_dataframe()
    assert isinstance(df, pd.DataFrame)
    assert len(df) == 4977


def test_load_reference_from_yml(tmp_path_factory: pytest.TempPathFactory, fixture_setup: SadieFixture) -> None:
    shortened_yaml = fixture_setup.get_shortened_yaml()
    references: References = References().from_yaml(shortened_yaml)
    outpath = tmp_path_factory.mktemp("test_load_reference_from_yml")
    output_db = references.make_airr_database(outpath)
    assert sorted([i.name for i in output_db.glob("*")]) == sorted([".references_dataframe.csv.gz", "aux_db", "Ig"])

    # test we can get a dataframe

    df = references.get_dataframe()
    assert isinstance(df, pd.DataFrame)

    # make a new reference from the dataframe
    new_ref = References().from_dataframe(df)
    pd._testing.assert_frame_equal(new_ref.get_dataframe(), df)


def test_reference_class(tmp_path_factory: pytest.TempPathFactory) -> None:
    """Test if we can JIT reference class."""
    ref_class = Reference()

    # Add one gene at a time
    ref_class.add_gene({"species": "human", "gene": "IGHV1-69*01", "source": "imgt"})
    ref_class.add_gene({"species": "human", "gene": "IGHD3-3*01", "source": "imgt"})
    ref_class.add_gene({"species": "human", "gene": "IGHJ6*01", "source": "imgt"})
    with pytest.raises(G3Error):
        # G3 does not have Gene
        ref_class.add_gene({"species": "human", "gene": "IGHV111-69*01", "source": "imgt"})
    with pytest.raises(ValidationError):
        # don't call it a database
        ref_class.add_gene({"species": "human", "gene": "IGHV111-69*01", "database": "imgt"})
    # Add many genes at a time
    genes: List[str] = []
    genes.append("IGHV1-69*01")
    genes.append("IGHD3-3*01")
    genes.append("IGHJ6*01")
    ref_class.add_genes("human", "imgt", genes)

    references = References()

    references.add_reference("human", ref_class)
    dataframe = references.get_dataframe()
    assert len(dataframe) == 3

    json_path = tmp_path_factory.mktemp("test_reference_class") / "references.json"
    dataframe.to_json(json_path, orient="records")
    assert set(References.from_json(json_path).get_dataframe()["gene"]) == set(dataframe["gene"])


def test_make_from_empty(tmp_path_factory: pytest.TempPathFactory) -> None:
    """Test when we create reference without pasing any data, it uses yaml"""
    tmpdir = tmp_path_factory.mktemp("test_creation_from_empty_reference")
    ref_class = References()
    output = ref_class.make_airr_database(tmpdir)
    assert sorted([i.name for i in output.glob("*")]) == sorted([".references_dataframe.csv.gz", "aux_db", "Ig"])
    partial = "IGHV6S2*01"
    assert f">{partial}\n" in (output / "Ig/blastdb/mouse/mouse_V.fasta").read_text()
    assert partial not in (output / "Ig/internal_data/mouse/mouse.ndm.imgt").read_text()
    # igblastn opens {name}_D for every query, so D-less names (camel, cat, goat) need one too
    assert [d.name for d in output.glob("Ig/blastdb/*") if not (d / f"{d.name}_D.ndb").exists()] == []


def test_G3_errors() -> None:
    """Test G3 errors"""
    with pytest.raises(G3Error):
        Reference(endpoint="https://mock.codes/202", use_germlines=False)


def test_missing_makeblast_df(tmp_path_factory: pytest.TempPathFactory, fixture_setup: SadieFixture) -> None:
    """Test the makeblast_df function with a missing blastdb"""
    fasta = fixture_setup.get_catnap_light_nt()
    bogus_file = fixture_setup.get_card()
    from sadie.reference.util import write_blast_db

    tmpdir = tmp_path_factory.mktemp("test_missing_makeblast_df")
    with pytest.raises(ValueError):
        write_blast_db(fasta, tmpdir.joinpath("missing.fasta"), "some_bogus_makeblastdb")
    with pytest.raises(RuntimeError):
        write_blast_db(bogus_file, tmpdir.joinpath("missing.fasta"))


def test_write_blast_db_titles_database_by_name(tmp_path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The title is the database name, so the output does not depend on where it was built"""
    import shutil
    import subprocess

    from sadie.reference.util import write_blast_db

    commands = []
    monkeypatch.setattr(shutil, "which", lambda _: "makeblastdb")
    monkeypatch.setattr(
        subprocess, "run", lambda cmd, **_: commands.append(cmd) or subprocess.CompletedProcess(cmd, 0, b"", b"")
    )

    write_blast_db(tmp_path / "input.fasta", tmp_path / "human_V")

    assert commands[0][commands[0].index("-title") + 1] == "human_V"


def test_make_hmm_files_writes_no_command_line(tmp_path) -> None:
    """A built HMM has no COM line, so the output does not depend on where it was built"""
    ref_class = Reference()
    ref_class.add_genes("human", "imgt", ["IGHV1-69*01", "IGHJ6*01"])
    references = References()
    references.add_reference("human", ref_class)

    references._make_hmm_files(tmp_path)

    assert b"\nCOM " not in (tmp_path / "hmms" / "human_H.hmm").read_bytes()


def test_cli(tmp_path_factory: pytest.TempPathFactory):
    """Confirm the CLI works as expected This runs the entire generation pipeline that ships with SADIE and checks that the file structure is exactly the same"""
    # Create runner
    runner = CliRunner()

    # these are the expected file structures
    # make a hierarchy of directories
    tmpdir = tmp_path_factory.mktemp("igblast_dir")

    # run the entire pipeline via CLICK cli
    # Pass string path to avoid any Path object serialization issues
    # Capture output to avoid I/O closed file errors in CI
    stdout_capture = io.StringIO()
    stderr_capture = io.StringIO()

    old_stdout = sys.stdout
    old_stderr = sys.stderr

    try:
        # Only redirect if we're in CI environment
        if os.environ.get("CI") == "true" or os.environ.get("GITHUB_ACTIONS") == "true":
            sys.stdout = stdout_capture
            sys.stderr = stderr_capture

        result = runner.invoke(app.make_igblast_reference, ["--outpath", str(tmpdir)], catch_exceptions=True)
    finally:
        # Restore original stdout/stderr
        sys.stdout = old_stdout
        sys.stderr = old_stderr

    if result.exit_code != 0:
        # Check if there's an exception before accessing output
        if result.exception:
            import traceback

            tb = "".join(
                traceback.format_exception(type(result.exception), result.exception, result.exception.__traceback__)
            )
            assert False, f"Command failed with exception:\n{tb}"
        else:
            # Only try to access output if no exception
            # Safely handle potential I/O errors
            try:
                output = result.output if hasattr(result, "output") else "No output available"
            except (ValueError, IOError):
                output = "Output unavailable due to I/O error"
            assert result.exit_code == 0, f"Command failed with output:\n{output}"

    # was the file actually output?
    assert os.path.exists(tmpdir)

    # assert we made an imgt and custom directory, but still don't know if anything is in it
    directories_created = glob.glob(str(tmpdir) + "/*")
    assert sorted(directories_created) == sorted([f"{tmpdir}/aux_db", f"{tmpdir}/Ig"])


def test_sequence_aware_dedup_prefers_higher_priority_provider(caplog: pytest.LogCaptureFixture) -> None:
    """Higher-priority provider's sequence is kept when names clash with different sequences.

    IGHA1*01: OGRDB has the full 1211-nt C gene; IMGT has a 306-nt excerpt.
    Adding OGRDB first, then IMGT, should keep only the OGRDB sequence and
    emit exactly one WARNING naming both providers.
    """
    import logging

    ref = Reference()
    ref.add_genes("human", "ogrdb", ["IGHA1*01"])
    assert len(ref.data) == 1
    ogrdb_seq = ref.data[0]["sequence"]

    with caplog.at_level(logging.WARNING, logger="Reference"):
        ref.add_genes("human", "imgt", ["IGHA1*01"])

    igha_entries = [d for d in ref.data if d["gene"] == "IGHA1*01"]
    assert len(igha_entries) == 1, "duplicate entry added despite different sequences"
    assert igha_entries[0]["sequence"] == ogrdb_seq, "OGRDB sequence should win"
    warning_records = [r for r in caplog.records if r.levelno == logging.WARNING and "IGHA1*01" in r.message]
    assert len(warning_records) == 1, f"expected 1 WARNING, got {len(warning_records)}"
    assert "different sequence" in warning_records[0].message


def test_sequence_aware_dedup_absent_from_first_provider(caplog: pytest.LogCaptureFixture) -> None:
    """A gene absent from the first provider is added from the second without a warning.

    IGHV1-69*i04 is an OGRDB-discovered allele absent from both live IMGT and the
    archived IMGT G3 collection.  When IMGT is processed first it silently skips the
    gene.  OGRDB is then processed and the gene is added normally.
    No WARNING should be logged.
    """
    import logging

    _gene = "IGHV1-69*i04"
    ref = Reference()
    # IMGT has no record — silent skip, no entry added
    with caplog.at_level(logging.WARNING, logger="Reference"):
        ref.add_genes("human", "imgt", [_gene])
    assert len(ref.data) == 0
    assert not any(_gene in r.message for r in caplog.records if r.levelno == logging.WARNING)

    caplog.clear()
    # OGRDB has the gene — should be added without WARNING
    with caplog.at_level(logging.WARNING, logger="Reference"):
        ref.add_genes("human", "ogrdb", [_gene])
    assert len(ref.data) == 1
    assert ref.data[0]["gene"] == _gene
    assert not any(_gene in r.message for r in caplog.records if r.levelno == logging.WARNING)


def test_sequence_aware_dedup_identical_sequences_no_warning(caplog: pytest.LogCaptureFixture) -> None:
    """Identical sequence across providers is silently deduplicated — no WARNING.

    IGHV1-2*02 is present in OGRDB, IMGT, and VDJbase with the same 296-nt sequence.
    Adding it from two providers should produce exactly one entry in ref.data and
    no WARNING-level log records.
    """
    import logging

    ref = Reference()
    ref.add_genes("human", "ogrdb", ["IGHV1-2*02"])
    assert len(ref.data) == 1

    with caplog.at_level(logging.WARNING, logger="Reference"):
        ref.add_genes("human", "imgt", ["IGHV1-2*02"])

    entries = [d for d in ref.data if d["gene"] == "IGHV1-2*02"]
    assert len(entries) == 1, "duplicate entry added for identical sequences"
    warning_records = [r for r in caplog.records if r.levelno == logging.WARNING and "IGHV1-2*02" in r.message]
    assert len(warning_records) == 0, f"unexpected WARNING: {[r.message for r in warning_records]}"
