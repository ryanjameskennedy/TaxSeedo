# Database

TaxSeedo searches a TaxSeedoDB database. Download a release from Zenodo, as below, or build
one with the TaxSeedoDB Snakemake workflow. Database releases are licensed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); cite the version you use by its DOI.

TaxSeedoDB 2026.12 covers 21,551 bacterial and 2,779 fungal species.
[How it works](method.md#building-the-database) describes which assemblies are used.

## Downloading the database

TaxSeedoDB 2026.12 is at [doi:10.5281/zenodo.25284719](https://doi.org/10.5281/zenodo.25284719).
The archive is 3.5 GB, unpacks to 11 GB and includes the search index. Download it with its
checksum, check it and unpack it:

```bash
curl -LO https://zenodo.org/records/25284719/files/taxseedodb-2026.12.tar.gz
curl -LO https://zenodo.org/records/25284719/files/taxseedodb-2026.12.tar.gz.sha256
sha256sum -c taxseedodb-2026.12.tar.gz.sha256
mkdir taxseedodb-2026.12
tar -xzf taxseedodb-2026.12.tar.gz -C taxseedodb-2026.12
```

Where `sha256sum` is missing, as on older macOS, use
`shasum -a 256 -c taxseedodb-2026.12.tar.gz.sha256`.

## Pointing TaxSeedo at the database

Pass `--db PATH` or set an environment variable:

```bash
export TAXSEEDO_DB=/path/to/TaxSeedoDB
```

`PATH` may be the TaxSeedoDB root, its `data` directory or its `db` directory.
`TAXSEEDODB_DATA_PATH`, used by earlier versions, is still read.

## The search index

The database stores its seeds as JSON. Loading the bacterial species file into Python takes
several gigabytes of memory, so TaxSeedo searches a compact index in `db/index/` instead.
Downloaded TaxSeedoDB releases include it. For a database you built yourself, or one without
`db/index/`, build it once:

```bash
taxseedo index
```

This writes `db/index/<kingdom>_<rank>/` next to the JSON files (it needs write access to the
database directory) and takes a few minutes for the full bacterial database. `classify` uses
the index automatically. Without it, `classify` still works but reads the JSON files on every
run and logs a warning.

Index only what you need with `--kingdom` and `--rank`, for example
`taxseedo index --kingdom bacteria --rank species`.

Once the index exists, `classify` no longer reads the seed files in `db/uniq/`. To save 8.2 GB
of disk, delete that directory, but only if you will not need to rebuild the index:
`taxseedo index` needs those files.

## Versions and format

A database is versioned by the year and month of its NCBI data, for example `2026.12`.
`db/manifest.json` records the version, the NCBI and taxonomy dates, the workflow commit that
built it and the `format` of its files.

TaxSeedo reads format 1 and stops with an error if a database has any other. A newer format
needs a newer TaxSeedo. The 2021.06 database (previously called 2022) has no manifest and is
read as format 1.

## Layout

```text
TaxSeedoDB/db/
├── manifest.json              version, format and provenance
├── uniq/                      seeds unique to one taxon: {"SEED": taxon_id, ...}
│   ├── bact_uniq_gen_seeds.json
│   ├── bact_uniq_spe_seeds.json
│   ├── bact_uniq_str_seeds.json
│   └── fung_uniq_{gen,spe,str}_seeds.json
├── taxids/taxid_name.json     {kingdom: {rank: {taxon_id: name}}}
├── counts/uniq_seed_counts.json  {kingdom: {rank: {taxon_id: unique seeds}}}
├── props/seed_props.json      {kingdom: {rank: {taxon_id: unique / total seeds}}}
└── index/                     search index, included in downloads or written by `taxseedo index`
    └── <kingdom>_<rank>/{seeds.npy, taxa.npy, taxon_ids.json}
```

Genus and species identifiers are NCBI taxonomy IDs. Strain identifiers are whatever the
database build used (synthetic numbers in TaxSeedoDB 2021.06, assembly accessions in later
builds); TaxSeedo treats all identifiers as opaque strings.
