"""Tests for species alias normalization in provider is_available and download methods.

Covers issue #43: Provider is_available and download skip the species alias.
"""

import pytest

_ALIAS_CASES = [
    ("rhesus_macaque", "macaque"),
    ("cynomolgus_monkey", "cynomolgus"),
    ("salmo_salar", "atlantic_salmon"),
]


def _seed_provider_dir(base: object, canonical: str) -> None:
    """Create a minimal canonical species directory that satisfies is_available."""
    import pathlib

    d = pathlib.Path(str(base)) / canonical
    d.mkdir(parents=True, exist_ok=True)
    (d / "IGHV.fasta").write_text(">gene\nATCG\n")


# ---------------------------------------------------------------------------
# IMGTProvider
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("alias,canonical", _ALIAS_CASES)
def test_imgt_is_available_accepts_alias(alias, canonical, tmp_path):
    from sadie.germlines.providers.imgt import IMGTProvider

    _seed_provider_dir(tmp_path, canonical)
    provider = IMGTProvider(data_dir=tmp_path)
    assert provider.is_available(canonical) is True
    assert provider.is_available(alias) is True


def test_imgt_is_available_unknown_alias_returns_false(tmp_path):
    from sadie.germlines.providers.imgt import IMGTProvider

    provider = IMGTProvider(data_dir=tmp_path)
    assert provider.is_available("totally_unknown_species_xyz") is False


@pytest.mark.parametrize("alias,canonical", _ALIAS_CASES)
def test_imgt_download_normalizes_alias(alias, canonical, tmp_path, monkeypatch):
    captured: list = []
    monkeypatch.setattr(
        "sadie.germlines.scripts.download_imgt.IMGTDownloader.download",
        lambda self, species, force=False: captured.extend(species) or {},
    )
    from sadie.germlines.providers.imgt import IMGTProvider

    IMGTProvider(data_dir=tmp_path).download([alias])
    assert captured == [canonical], f"Expected [{canonical}], got {captured}"


# ---------------------------------------------------------------------------
# OGRDBProvider
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("alias,canonical", _ALIAS_CASES)
def test_ogrdb_is_available_accepts_alias(alias, canonical, tmp_path):
    from sadie.germlines.providers.ogrdb import OGRDBProvider

    _seed_provider_dir(tmp_path, canonical)
    provider = OGRDBProvider(data_dir=tmp_path)
    assert provider.is_available(canonical) is True
    assert provider.is_available(alias) is True


def test_ogrdb_is_available_unknown_alias_returns_false(tmp_path):
    from sadie.germlines.providers.ogrdb import OGRDBProvider

    provider = OGRDBProvider(data_dir=tmp_path)
    assert provider.is_available("totally_unknown_species_xyz") is False


@pytest.mark.parametrize("alias,canonical", _ALIAS_CASES)
def test_ogrdb_download_normalizes_alias(alias, canonical, tmp_path, monkeypatch):
    captured: list = []
    monkeypatch.setattr(
        "sadie.germlines.scripts.download_ogrdb.OGRDBDownloader.download",
        lambda self, species: captured.extend(species),
    )
    from sadie.germlines.providers.ogrdb import OGRDBProvider

    OGRDBProvider(data_dir=tmp_path).download([alias])
    assert captured == [canonical], f"Expected [{canonical}], got {captured}"


# ---------------------------------------------------------------------------
# VDJbaseProvider
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("alias,canonical", _ALIAS_CASES)
def test_vdjbase_is_available_accepts_alias(alias, canonical, tmp_path):
    from sadie.germlines.providers.vdjbase import VDJbaseProvider

    _seed_provider_dir(tmp_path, canonical)
    provider = VDJbaseProvider(data_dir=tmp_path)
    assert provider.is_available(canonical) is True
    assert provider.is_available(alias) is True


def test_vdjbase_is_available_unknown_alias_returns_false(tmp_path):
    from sadie.germlines.providers.vdjbase import VDJbaseProvider

    provider = VDJbaseProvider(data_dir=tmp_path)
    assert provider.is_available("totally_unknown_species_xyz") is False


@pytest.mark.parametrize("alias,canonical", _ALIAS_CASES)
def test_vdjbase_download_normalizes_alias(alias, canonical, tmp_path, monkeypatch):
    captured: list = []

    def fake_download_species(self, species):
        captured.append(species)

    monkeypatch.setattr(
        "sadie.germlines.providers.vdjbase.VDJbaseProvider._download_species",
        fake_download_species,
    )
    from sadie.germlines.providers.vdjbase import VDJbaseProvider

    VDJbaseProvider(data_dir=tmp_path).download([alias])
    assert captured == [canonical], f"Expected [{canonical}], got {captured}"
