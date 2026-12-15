import json
import logging

import numpy as np
import pytest

from taxseedo.database import (
    DATABASE_FORMAT,
    DatabaseError,
    HitCounter,
    SeedDatabase,
    SeedIndex,
    resolve_db_path,
)
from taxseedo.seeds import encode_seed

SEEDS = {
    "ACGTACGTACGTACGTACGTACGT": 1280,
    "TTTTGGGGCCCCAAAATTTTGGGG": 1280,
    "GGGGGGGGGGGGGGGGGGGGGGGG": "GCA_000013425.1",
    "ACGTNCGTACGTACGTACGTACGT": 573,
}


@pytest.mark.parametrize("suffix", ["", "data", "data/db"])
def test_resolve_db_path(synthetic_db, suffix):
    assert resolve_db_path(synthetic_db.root / suffix) == synthetic_db.db


@pytest.mark.parametrize("variable", ["TAXSEEDO_DB", "TAXSEEDODB_DATA_PATH"])
def test_resolve_db_path_from_environment(synthetic_db, monkeypatch, variable):
    monkeypatch.delenv("TAXSEEDO_DB", raising=False)
    monkeypatch.delenv("TAXSEEDODB_DATA_PATH", raising=False)
    monkeypatch.setenv(variable, str(synthetic_db.root))
    assert resolve_db_path() == synthetic_db.db


def test_resolve_db_path_errors(tmp_path, monkeypatch):
    monkeypatch.delenv("TAXSEEDO_DB", raising=False)
    monkeypatch.delenv("TAXSEEDODB_DATA_PATH", raising=False)
    with pytest.raises(DatabaseError, match="No database given"):
        resolve_db_path()
    with pytest.raises(DatabaseError, match="No TaxSeedo database found"):
        resolve_db_path(tmp_path)


@pytest.mark.parametrize("chunk_size", [7, 50, 1 << 20])
def test_index_from_json_streams_chunks(tmp_path, chunk_size):
    path = tmp_path / "seeds.json"
    path.write_text(json.dumps(SEEDS))
    index = SeedIndex.from_json(path, chunk_size=chunk_size)
    assert len(index) == 3
    assert np.all(np.diff(index.seeds.astype(np.int64)) > 0)
    stored = {int(s): index.taxon_ids[t] for s, t in zip(index.seeds, index.taxa)}
    assert stored == {
        encode_seed("ACGTACGTACGTACGTACGTACGT"): "1280",
        encode_seed("TTTTGGGGCCCCAAAATTTTGGGG"): "1280",
        encode_seed("GGGGGGGGGGGGGGGGGGGGGGGG"): "GCA_000013425.1",
    }


def test_index_from_empty_json(tmp_path):
    path = tmp_path / "seeds.json"
    path.write_text("{}")
    index = SeedIndex.from_json(path)
    assert len(index) == 0
    assert index.count_hits(np.array([1], dtype=np.uint64)) == {}


def test_index_save_load_and_count(tmp_path):
    path = tmp_path / "seeds.json"
    path.write_text(json.dumps(SEEDS))
    SeedIndex.from_json(path).save(tmp_path / "index")
    index = SeedIndex.load(tmp_path / "index")
    query = np.array(
        [
            encode_seed("ACGTACGTACGTACGTACGTACGT"),
            encode_seed("ACGTACGTACGTACGTACGTACGT"),
            encode_seed("TTTTGGGGCCCCAAAATTTTGGGG"),
            encode_seed("GGGGGGGGGGGGGGGGGGGGGGGG"),
            encode_seed("TTTTTTTTTTTTTTTTTTTTTTTT"),
            0,
        ],
        dtype=np.uint64,
    )
    assert index.count_hits(query) == {"1280": 3, "GCA_000013425.1": 1}
    assert index.count_hits(np.empty(0, dtype=np.uint64)) == {}


def test_hit_counter_counts_distinct_seeds_across_batches(tmp_path):
    path = tmp_path / "seeds.json"
    path.write_text(json.dumps(SEEDS))
    index = SeedIndex.from_json(path)
    repeated = encode_seed("ACGTACGTACGTACGTACGTACGT")
    other = encode_seed("TTTTGGGGCCCCAAAATTTTGGGG")
    counter = HitCounter(index)
    counter.add(np.array([repeated, repeated, 0], dtype=np.uint64))
    counter.add(np.array([repeated, other], dtype=np.uint64))
    counter.add(np.empty(0, dtype=np.uint64))
    taxon = index.taxon_ids.index("1280")
    assert counter.distinct()[taxon] == 2
    assert counter.hits[taxon] == 4
    assert HitCounter(index).distinct().sum() == 0


def test_open_reports_missing_files(fresh_db):
    (fresh_db.db / "props" / "seed_props.json").unlink()
    with pytest.raises(DatabaseError, match="seed_props.json"):
        SeedDatabase.open(fresh_db.root)


@pytest.mark.parametrize("manifest", [{"version": "2026.12", "format": DATABASE_FORMAT}, {}])
def test_open_accepts_supported_format(fresh_db, manifest):
    (fresh_db.db / "manifest.json").write_text(json.dumps(manifest))
    assert SeedDatabase.open(fresh_db.root).manifest() == manifest


def test_open_accepts_database_without_manifest(synthetic_db):
    assert SeedDatabase.open(synthetic_db.root).manifest() == {}


@pytest.mark.parametrize("other_layout", [False, True])
def test_open_refuses_unsupported_format(fresh_db, other_layout):
    (fresh_db.db / "manifest.json").write_text(json.dumps({"format": DATABASE_FORMAT + 1}))
    if other_layout:
        (fresh_db.db / "taxids" / "taxid_name.json").unlink()
    with pytest.raises(DatabaseError, match=f"has format {DATABASE_FORMAT + 1}.*Upgrade TaxSeedo"):
        SeedDatabase.open(fresh_db.root)


def test_open_reports_unreadable_manifest(fresh_db):
    (fresh_db.db / "manifest.json").write_text('{"format": ')
    with pytest.raises(DatabaseError, match="Cannot read .*manifest.json"):
        SeedDatabase.open(fresh_db.root)


def test_taxon_metadata(synthetic_db):
    database = SeedDatabase.open(synthetic_db.root)
    taxon = database.taxon("bacteria", "species", "1001")
    assert taxon.name == "Alphacoccus primus"
    assert taxon.unique_seeds == 120
    assert taxon.unique_proportion == pytest.approx(0.75)


def test_index_falls_back_to_json_then_uses_built_index(fresh_db, caplog):
    database = SeedDatabase.open(fresh_db.root)
    assert ("bacteria", "species") in database.available()
    with caplog.at_level(logging.WARNING, logger="taxseedo"):
        from_json = database.index("bacteria", "species")
    assert "taxseedo index" in caplog.text
    assert database.index("bacteria", "species") is from_json

    database.build_index("bacteria", "species")
    assert (fresh_db.db / "index" / "bacteria_species" / "seeds.npy").is_file()
    reloaded = SeedDatabase.open(fresh_db.root).index("bacteria", "species")
    assert np.array_equal(np.asarray(reloaded.seeds), from_json.seeds)
    assert [reloaded.taxon_ids[t] for t in reloaded.taxa] == [
        from_json.taxon_ids[t] for t in from_json.taxa
    ]


def test_missing_rank_raises(fresh_db):
    (fresh_db.db / "uniq" / "fung_uniq_str_seeds.json").unlink()
    database = SeedDatabase.open(fresh_db.root)
    assert ("fungi", "strain") not in database.available()
    with pytest.raises(DatabaseError, match="no fungi strain seeds"):
        database.index("fungi", "strain")
    with pytest.raises(DatabaseError, match="No fungi strain seed file"):
        database.build_index("fungi", "strain")
