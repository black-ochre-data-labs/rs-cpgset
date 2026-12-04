# rs-cpgset

Build a cohort-wide CpG index from per-individual BED-like files (methylfix output).

The output is a single table of all CpG sites observed in the cohort, with totals
for how many individuals share each site, genotype (`het` / `hom`), classification,
and how many had `hom_created`, `de_novo`, or `offset_cpg` set to `true`.

## Usage

```bash
cargo run --release -- -fofn cohort.fofn -output cohort_cpg.tsv.gz
```

Required flags: `-fofn` (file-of-filenames) and `-output` (TSV path). Optional
`-seed largest` processes the largest file first (same counts; may reduce map
growth churn). Optional `-base` seeds counts from a previously written tally TSV
before ingesting the FOFN. Accepts `-name`, `--name`, and `-name=value`.

```bash
cargo run --release -- -fofn cohort.fofn -seed largest -output cohort_cpg.tsv
```

Update an existing table with more samples (same `-base` and `-output` path is
allowed; the tool writes a temp file then renames):

```bash
cargo run --release -- -base cohort_cpg.tsv.gz -fofn new_samples.fofn -output cohort_cpg.tsv.gz
```

There are no sample IDs: re-listing files already reflected in `-base` will
double-count those observations.

Paths ending in `.gz` are gzip-compressed on write and decompressed on read.

## Input columns

Each row is either **3-column BED** or **8-column methylfix TSV** (chosen by
field count). A methylfix header row is skipped. Blank lines and `#` comments
are skipped.

### 3-column BED

| Column | Field |
| :----: | :---- |
| 1 | Chromosome |
| 2 | Start (0-based) |
| 3 | End (0-based, half-open; width 2) |

Only `count` is incremented.

### 8-column methylfix TSV

Header (when present):

```
chrom	start	end	hom_created	classification	de_novo	offset_cpg	genotype
```

| Column | Field |
| :----: | :---- |
| 1 | Chromosome |
| 2 | Start (0-based) |
| 3 | End (0-based, half-open; width 2) |
| 4 | `hom_created` (`true` or `false`) |
| 5 | Classification (`ignore`, `confounding`, `non-confounding`, `ambiguous`) |
| 6 | `de_novo` (`true` or `false`) |
| 7 | `offset_cpg` (`true` or `false`) |
| 8 | Genotype (`het` or `hom`) |

Each row increments `count`, one genotype bucket, and one classification bucket.
Boolean tallies increment only when the value is exactly `true`.

**FOFN:** one path per line; blank/`#` lines skipped; first field only if the
line has spaces or tabs after the path.

## Output columns

Tab-separated with header:

```
chrom	start	end	count	het	hom	ignore	confounding	non_confounding	ambiguous	hom_created	de_novo	offset_cpg
```

`end` is always `start + 2`. Rows with `end != start + 2` are rejected at parse time.

## Chromosome order

Output rows are karyotypic, then by `i32` start within a chromosome name:

1. Primary names with a case-insensitive `chr` prefix and a digit-only suffix
   whose integer value is 1–22 (`chr01` counts as chromosome 1), then `chrX`,
   `chrY`, then `chrM`.
2. Names in the same primary rank use GNU version order (`sort -V` /
   gnulib `filevercmp`).
3. Every other name is one trailing group, also in GNU version order. That
   includes alt/random/unlocalized contigs, `chrEBV`, `chrMT`, `chr23`,
   unprefixed names (`1`, `10`, `2`, `X`, `MT`), and names that do not start
   with `chr`.
4. Identical chromosome bytes: smaller `i32` start first.

`chrMT` is **not** an alias of `chrM`; it sorts in the trailing group.

Example primary names plus a few others:

```text
chr1, chr2, chr10, chr22, chrX, chrY, chrM,
then version order: 1, 2, 10, chr1_KI270706v1_random, chr2_KI270716v1_random,
chr10_KI270719v1_random, chrEBV, chrMT, chrUn_GL000220v1
```
