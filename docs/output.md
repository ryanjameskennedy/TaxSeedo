# Output

## Classification CSV

One row per taxon with at least `--min_count` unique seed hits, sorted by `Count`:

| Column | Meaning |
| ------ | ------- |
| `Sequence description` | Contig header (only with `--contig`) |
| `Kingdom` | `Bacteria` or `Fungi` |
| `Genus` / `Species` / `Strain` | Taxon name at the requested rank |
| `Taxon ID` | Database identifier of the taxon |
| `Count` | Query seeds that are unique to this taxon |
| `Normalised count` | `Count` divided by the fraction of the taxon's seeds that are unique |
| `Proportion of unique seeds (%)` | `Count` as a percentage of the taxon's unique seeds |
| `Total unique seed count` | Unique seeds of this taxon in the database |

`Proportion of unique seeds (%)` is the most direct measure of how completely a taxon is
represented in the query. An assembly of a type strain typically finds most of its taxon's
unique seeds; a genome of a different strain of the same species finds fewer, because
any mismatch in the 27 bp after a start codon breaks a seed.

`Normalised count` compensates for taxa that share many genes with their relatives (and so
have few unique seeds): it estimates how many of the taxon's seeds, unique or not, the query
contains.

If no taxon reaches `--min_count`, the CSV has only its header and no chart is drawn.

## Figures

`<output>.png`
: Donut chart of the reported taxa (top 20, the rest grouped as "Other"), coloured by
  kingdom. With `--predict` it includes a bar showing the probability that the top hit is
  correct.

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
