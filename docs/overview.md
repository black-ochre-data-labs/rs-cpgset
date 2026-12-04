# rs-cpgset

`rs-cpgset` builds a cohort-wide index of CpG dinucleotides from per-individual interval files. It reads a file-of-filenames, streams each file once, and writes one tab-separated row per distinct site. Each row records how many input observations fell on that site, split by genotype, classification, and three boolean flags when those fields are present.

The program does not call genotypes or classifications. It tallies labels already written by an upstream caller, typically methylfix. It also does not deduplicate rows. A count is the number of input rows for a site, which equals the number of individuals only when each individual contributes at most one row per site.

Version 0.1.0. This is a Rust port of `build_cpg_index`. For the same inputs the numeric columns match that tool. Row order does not: `rs-cpgset` writes karyotypic chromosome order, described below.

## Site definition

A site is a chromosome name plus a 0-based start. The interval is half-open and must be exactly two bases wide (`end = start + 2`), the span of one CpG. The end coordinate is checked and then discarded; it is not part of the key. On output, `end` is always rewritten as `start + 2`.

Chromosome identity is the raw name bytes. `chr1`, `CHR1`, and `chr01` are three different sites. Names are not normalised, and `chrMT` is not treated as `chrM`. Coordinates are signed 32-bit integers. A start that does not fit, or an end that is not `start + 2`, is a parse error and the run stops.

## Inputs

The command line takes a file-of-filenames (`-fofn`) and an output path (`-output`). Optional `-base` points at a previously written cohort tally TSV (plain or `.gz`) used to seed counts before the FOFN is read. The FOFN lists one path per line. Blank lines and lines whose first non-whitespace character is `#` are skipped. If a line contains a space or tab, only the first field is used as the path.

Each listed file is plain text or gzip (any path ending in `.gz`, including multi-member gzip). A line is skipped when it is empty, starts with `#`, or is exactly the methylfix header:

```text
chrom	start	end	hom_created	classification	de_novo	offset_cpg	genotype
```

Every other line must be one of two shapes, chosen by tab-field count:

| Shape | Fields | What is tallied |
| :---- | :----- | :-------------- |
| BED | `chrom`, `start`, `end` | `count` only |
| methylfix | the eight columns above | `count`, one genotype, one classification, and each boolean that is `true` |

Accepted values are exact byte strings:

- Booleans: `true`, `false`. Only `true` increments `hom_created`, `de_novo`, or `offset_cpg`.
- Genotype: `het`, `hom`.
- Classification: `ignore`, `confounding`, `non-confounding`, `ambiguous`.

Any other field count, label, or boolean is an error. Leading zeros in coordinates are accepted; a leading `+` is not. The run is single-pass and fails on the first bad line (`file:line: message` on stderr, exit code 1).

## Aggregation

Files are read one at a time into one in-memory table. The key is an interned chromosome name and the start coordinate. Observations of the same key are summed, including repeated rows inside one file and the same path listed more than once in the FOFN. There is no sample identifier in the input, so the program cannot collapse to one observation per individual.

For an 8-column row the increments are:

- `count` by 1
- `het` or `hom` by 1
- exactly one of `ignore`, `confounding`, `non_confounding`, `ambiguous` by 1
- `hom_created`, `de_novo`, and `offset_cpg` by 1 when that field is `true`

The three boolean flags are independent. A row may increment more than one of them. A 3-column BED row increments `count` only, so genotype, classification, and boolean columns can be smaller than `count` when the two formats are mixed on one site.

`-seed largest` reads the largest file first (size on disk; a missing file is treated as size 0). It changes only the read order. The finished counts are the same as FOFN order.

### Updating an existing table

When `-base` is set, the run loads that tally TSV into the in-memory table first (exact output header required; `end` must be `start + 2`; duplicate sites are rejected), then adds observations from the FOFN as usual. Site counts are summed.

For the same set of observations, a run with `-base` plus new FOFN files produces the same output rows and counts as a single run whose FOFN lists every underlying sample file. Schema and sort order are unchanged.

**Double-counting:** there is no sample identifier. If a sample’s observations are already reflected in `-base` and that sample (or an equivalent file) is also listed in `-fofn`, those observations are counted twice. Only put *new* sample paths in the FOFN when updating.

`-output` may be the same path as `-base`. In that case the new table is written to a sibling temporary file and renamed onto `-output` after a successful finish.

## Output

A single TSV, gzip-compressed when the path ends in `.gz`. The header is:

```text
chrom	start	end	count	het	hom	ignore	confounding	non_confounding	ambiguous	hom_created	de_novo	offset_cpg
```

One data row per distinct site. Column relationships, when every row for that site was 8-column methylfix:

- `count = het + hom`
- `count = ignore + confounding + non_confounding + ambiguous`
- each of `hom_created`, `de_novo`, and `offset_cpg` is at most `count`

`non-confounding` in the input is written as `non_confounding`. Counts are unsigned 32-bit integers.

Rows are ordered for presentation only. Sorting does not merge sites.

1. Primary sequence names, case-insensitive `chr` prefix: digit-only suffixes whose value is 1–22 (`chr01` ranks with chromosome 1, but stays a distinct site from `chr1`), then `chrX`, `chrY`, then `chrM`.
2. Names that share a primary rank are ordered with GNU version order (`sort -V`).
3. Every other name is one trailing group in that same version order. This includes alt, random, and unlocalized contigs, `chrEBV`, `chrMT`, `chr23`, and unprefixed names (`1`, `10`, `2`).
4. Within one chromosome name, ascending start.

Example:

```text
chr1, chr2, chr10, chr22, chrX, chrY, chrM,
then: 1, 2, 10, chr1_KI270706v1_random, chr2_KI270716v1_random,
chr10_KI270719v1_random, chrEBV, chrMT, chrUn_GL000220v1
```

## Design

```text
optional -base TSV → load into in-memory table
FOFN → stream each file → parse each row → add into an in-memory table
     → sort chromosome names, then start → write TSV
```

The table is columnar per chromosome (sorted starts and a parallel vector of counts) rather than one hash map of sites. New coordinates are buffered and merged so the columns stay sorted. The index is held entirely in memory; there is no parallelism and no disk spill. After a successful write the in-memory table is empty.

These choices affect runtime and memory, not the counts or the output schema.

## Notes for a methods section

State the input format (BED, methylfix, or both), the cohort size, and that each individual file contained at most one row per CpG if `count` is described as the number of individuals. Otherwise describe `count` as the number of observations.

The classification and boolean columns are cohort sums of upstream labels. `rs-cpgset` does not decide whether a CpG is confounding, de novo, offset, or created as homozygous.

Sites are matched on the chromosome string and the 0-based start of a 2 bp interval. Reference names must already agree across individuals; `chr1` and `1` are not joined. Intervals that are not width 2 are excluded by failing the run rather than being resized.

Processing order, including `-seed largest`, does not change the table. Gzip changes only the file encoding. Incremental runs with `-base` match a one-shot run over the same observations; overlapping samples between `-base` and `-fofn` double-count.
