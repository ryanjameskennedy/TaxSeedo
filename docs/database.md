# Database

TaxSeedo searches a TaxSeedoDB database. Download a prebuilt release (see the
[TaxSeedoDB repository](https://github.com/ryanjameskennedy/TaxSeedoDB) for the current
download link and checksum) or build one with the TaxSeedoDB Snakemake workflow. Database
releases are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Pointing TaxSeedo at the database

Pass `--db PATH` or set an environment variable:

```bash
export TAXSEEDO_DB=/path/to/TaxSeedoDB
```

`PATH` may be the TaxSeedoDB root, its `data` directory or its `db` directory.
`TAXSEEDODB_DATA_PATH`, used by earlier versions, is still read.

## Building the index

The database stores its seeds as JSON. Loading the bacterial species file into Python takes
several gigabytes of memory, so convert it once into a compact index:

```bash
taxseedo index
```

This writes `db/index/<kingdom>_<rank>/` next to the JSON files (it needs write access to the
database directory) and takes a few minutes for the full bacterial database. `classify` uses
the index automatically. Without it, `classify` still works but reads the JSON files on every
run and logs a warning.

Index only what you need with `--kingdom` and `--rank`, for example
`taxseedo index --kingdom bacteria --rank species`.

## Layout

```text
TaxSeedoDB/data/db/
├── uniq/                      seeds unique to one taxon: {"SEED": taxon_id, ...}
│   ├── bact_uniq_gen_seeds.json
│   ├── bact_uniq_spe_seeds.json
│   ├── bact_uniq_str_seeds.json
│   └── fung_uniq_{gen,spe,str}_seeds.json
├── taxids/taxid_name.json     {kingdom: {rank: {taxon_id: name}}}
├── counts/uniq_seed_counts.json  {kingdom: {rank: {taxon_id: unique seeds}}}
├── props/seed_props.json      {kingdom: {rank: {taxon_id: unique / total seeds}}}
└── index/                     written by `taxseedo index`
    └── <kingdom>_<rank>/{seeds.npy, taxa.npy, taxon_ids.json}
```

Genus and species identifiers are NCBI taxonomy IDs. Strain identifiers are whatever the
database build used (synthetic numbers in TaxSeedoDB releases up to 2022, assembly
accessions in later builds); TaxSeedo treats all identifiers as opaque strings.
