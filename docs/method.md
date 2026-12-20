# How it works

## Seeds

A seed is the 24 nucleotides directly downstream of an `ATG` start codon (27 bp including
the codon). Seeds are anchored to gene starts because these are conserved within a taxon
while differing between taxa, and because a genome has only a few thousand of them: a
database of one seed per gene is far smaller than one holding every k-mer of every genome.

## Building the database

TaxSeedoDB takes the annotated coding sequences (CDS) of NCBI assemblies and, for every CDS
starting with `ATG`, records the seed and the genus, species and strain it came from. At each
rank a seed is kept only if it belongs to exactly one taxon. For every taxon the database also
stores its number of unique seeds and the fraction of its seeds that are unique.

- **Bacteria** are represented by the assemblies NCBI marks as type material. They come from
  RefSeq, or from GenBank for species with none in RefSeq. Assemblies that RefSeq rejected for
  many frameshifted proteins are left out: a frameshift makes the annotation restart in the
  middle of a gene, and the false start would become a seed that matches other species.
- **Fungi** are represented by every GenBank assembly with CDS annotation.

## Classifying a query

Query sequences are not annotated. TaxSeedo instead takes the 24 nt after *every* `ATG` on
both strands, which includes all true gene starts plus many internal `ATG`s. The extra seeds
cost little: a random 24-mer has a negligible chance of matching a database seed, so they
simply find nothing.

Seeds are packed into 48-bit integers (two bits per base) and looked up in a sorted array.
Input is read in batches of at most 1 Mbp, long sequences in overlapping pieces, and only the
database seeds found so far are kept between batches, so memory grows neither with the size of
a genome or read set nor with the number of inputs. For each taxon
TaxSeedo counts the distinct unique seeds found (`Count`) and every match including repeats
(`Seed hits`). Taxa with a `Count` below `--min_count` are dropped. At species and strain
level the share of a taxon's unique seeds that were found is converted into an estimated
ANI, and taxa below `--min_ani` are set aside, as described in [Output](output.md).

## Limitations

Keep these in mind when interpreting results:

- **Type strains only (bacteria).** Uniqueness is decided against the type strains in the
  database. A seed unique to species A among type strains may still occur in non-type strains
  of species B, so close relatives of the true species can also collect hits. Use the
  `Proportion of unique seeds (%)` column and, when it matters, confirm with ANI.
- **Exact matching.** Any substitution in the 27 bp after a start codon loses that seed. At
  95 % identity only about 0.95²⁷ ≈ 25 % of seeds survive, so queries from species missing
  from the database find few hits, and sequencing errors reduce counts for reads. A query
  from a species missing from the database can still collect enough hits on a relative to
  pass `--min_count`, and `--min_ani` only removes the more distant ones. See
  [What a species call means](output.md#what-a-species-call-means).
- **Estimated ANI is approximate.** It assumes seeds are lost evenly across the genome. Read
  sets with a high error rate (for example older nanopore data) lose more seeds than their
  identity implies and are estimated low.
- **Strain level.** Three-quarters of the bacterial species in TaxSeedoDB 2026.12 have a single
  assembly, so strain-level results mostly repeat the species result.
- **ATG starts only.** Genes starting with `GTG` or `TTG` (common in bacteria) contribute no
  seeds.
- **Fungal coverage.** Only fungal assemblies with CDS annotation in GenBank are included,
  which is a small fraction of described fungal species. Accuracy has been measured on
  bacteria only.
- **No abundance estimation.** `Count` measures how much of a taxon's seed set was found,
  not how much of the sample it makes up, so it should not be read as relative abundance in
  mixed samples.
