# Output

## Classification CSV

One row per taxon with at least `--min_count` of its unique seeds found, sorted by `Count`.
At species and strain level, taxa whose `Estimated ANI (%)` is below `--min_ani` are left
out (see below).

| Column | Meaning |
| ------ | ------- |
| `Sequence description` | Contig header (only with `--contig`) |
| `Kingdom` | `Bacteria` or `Fungi` |
| `Genus` / `Species` / `Strain` | Taxon name at the requested rank |
| `Taxon ID` | Database identifier of the taxon |
| `Count` | Distinct unique seeds of this taxon found in the query |
| `Seed hits` | Query seeds matching this taxon's unique seeds, repeats included |
| `Normalised count` | `Count` divided by the fraction of the taxon's seeds that are unique |
| `Proportion of unique seeds (%)` | `Count` as a percentage of the taxon's unique seeds |
| `Estimated ANI (%)` | Identity between query and taxon implied by the share of seeds found (species and strain, not with `--contig`) |
| `Total unique seed count` | Unique seeds of this taxon in the database |

`Count` counts each seed once, however often it occurs, so it is comparable between an
assembly and reads of the same genome. `Seed hits` grows with sequencing depth; for reads,
`Seed hits / Count` is roughly the depth at gene starts.

`Proportion of unique seeds (%)` is the most direct measure of how completely a taxon is
represented in the query. An assembly of a type strain typically finds most of its taxon's
unique seeds; a genome of a different strain of the same species finds fewer, because
any mismatch in the 27 bp after a start codon breaks a seed.

`Estimated ANI (%)` turns that proportion into an identity: a seed survives only if all 27
of its bases match, so a query at identity *a* finds about *a*²⁷ of the taxon's seeds and
the estimate is `100 × proportion^(1/27)`. For FASTQ input the proportion is first divided
by the share of seeds expected to have been sequenced at all, worked out from how often
found seeds recur (`Seed hits / Count`), so low-depth read sets are not mistaken for
distant relatives. The estimate is coarse: genes differ in conservation, and a genome
assembly may lack some of a taxon's genes. Genomes of the named species usually score above
93 %, but so do many genomes of a close relative that is missing from the database (see
[What a species call means](#what-a-species-call-means)).

With the default `--min_ani 88`, a species hit below 88 % is not reported. If that leaves
no hit, the sample is *unresolved at species level*: the log names the closest species and
its estimated ANI, and the most likely explanation is that the query's species is not in the
database. Classify with `--genus`, or confirm with `taxseedo ani` against a reference.
`--min_ani 0` reports every taxon regardless.

`Normalised count` compensates for taxa that share many genes with their relatives (and so
have few unique seeds): it estimates how many of the taxon's seeds, unique or not, the query
contains.

If no taxon reaches `--min_count` and `--min_ani`, the CSV has only its header and no chart
is drawn.

## What a species call means

TaxSeedo names the closest species in the database. Read a species call as "this species, or a
close relative that is not in the database".

The difference matters when the true species is missing. As a test, 134 genomes were classified
after their 86 species had been left out of TaxSeedoDB 2026.12:

| Outcome | Genomes |
| ------- | ------- |
| Named as another species | 98 (95 in the right genus) |
| Unresolved at species level | 6 |
| No hit | 30 |

The wrong calls had an estimated ANI of 88 to 99.6 % (median 94 %), and half of the named
species were at least 95 % ANI to the genome, the usual species boundary. No `--min_ani` value
separates them from correct calls, so:

- trust the genus more than the species;
- treat a species call with an estimated ANI below about 93 % as doubtful, but do not take a
  higher one as proof;
- when the species matters, compare the genome with the type strains of the genus using
  `taxseedo ani`.

A call can also differ from the species on a genome's NCBI record. Of 94 benchmark genomes whose
species was in the database, TaxSeedo gave 9 another name, and all 9 were closer by ANI to the
species it named. Recently split species, such as *Enterococcus faecium* and *E. lactis*, are a
common cause.

## Figures

`<output>.png`
: Donut chart of the reported taxa (top 20, the rest grouped as "Other"), coloured by
  kingdom.

`<output>_<contig>.png`
: One donut chart per contig with hits (`--contig`).

`<output>_bubble_plot.png`
: All reported taxa per kingdom, with bubble area scaled by log count (`--metagenomic`).

## ANI table

`taxseedo ani` writes `ani_results_<suffix>.tsv` with the columns `query`, `reference` and
`ani` (percent identity).

## Merged ANI and dDDH table

`taxseedo merge` writes the GGDC columns with genome names replaced by species names
(isolates keep their file name), plus `ANI` and `Relationship` (`Intraspecific`,
`Interspecific`, `Intergenus` or `Isolate`). `DDH.1` holds the GGDC formula 2 dDDH estimate,
which `visualise` plots.
