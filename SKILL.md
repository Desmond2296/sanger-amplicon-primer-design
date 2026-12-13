---
name: sanger-amplicon-primer-design
description: Design and validate genomic PCR amplicons and Sanger sequencing primers around CRISPR sgRNA cut sites. Use when an AI agent is given sgRNA positions or guide sequences for any human, mouse, or custom-reference locus and needs to group nearby sites into shared amplicons, calculate primer Tm/GC/secondary structure, check sequencing distance, add internal sequencing primers, assess whole-genome PCR specificity with UCSC isPcr, and produce an order-ready primer table.
---

# Sanger Amplicon Primer Design

Design target-site PCR and Sanger assays from genomic cut coordinates.

Resolve all `scripts/` and `references/` paths relative to the directory containing this `SKILL.md`. The command examples below assume that directory is the current working directory.

```text
PCR F ---> [ cut 1 -------- cut 2 ] <--- PCR R
             ^ use nearest clean read ^
```

## Required Inputs

Obtain:

- genome assembly and matching reference FASTA,
- chromosome,
- one-based Cas9 cut coordinate for each guide,
- guide identifier.

If the supplied position is a protospacer start, genomic interval, or an unspecified design-tool coordinate, resolve it against the stated assembly before primer design. Never silently treat an ambiguous coordinate as a cut site.

Guide CSV:

```csv
guide,chrom,position
g1,chr11,35177891
g2,chr11,35178088
g3,chr11,35179187
```

The `chrom` column may be omitted when `--chrom` is supplied. Extra columns are preserved only in the user's source file; the design script needs the three fields above.

## Workflow

1. Confirm that the FASTA and coordinates use the same assembly.
2. Run `scripts/design_sanger_amplicons.py`.
3. Inspect every `status`, `sanger_status`, and specificity result.
4. Run whole-genome `isPcr` before calling a PCR pair acceptable.
5. Report PCR primers separately from sequencing-only primers.
6. Provide an order-ready table with every sequence written 5' to 3'.

Example:

```bash
python3 scripts/design_sanger_amplicons.py \
  --guides guides.csv \
  --reference /path/to/assembly.genome.fa \
  --output-prefix output/locus \
  --ispcr /path/to/isPcr
```

For a guide table without `chrom`:

```bash
python3 scripts/design_sanger_amplicons.py \
  --guides guides.csv \
  --chrom chr11 \
  --reference /path/to/assembly.genome.fa \
  --output-prefix output/locus \
  --ispcr /path/to/isPcr
```

The reference must have a matching `.fai` index. The script uses `primer3-py`. Install or expose UCSC `isPcr` separately; if it is unavailable, the script writes the query file and marks specificity as not tested.

## Design Rules

- Greedily combine adjacent cuts only when a product of at most 2,500 bp can preserve Sanger-readable flanks.
- Target PCR primer Tm near 62 C and GC between 40% and 65%.
- Prefer each cut 150-700 bp from at least one sequencing primer 3' end.
- Treat 100-149 bp as borderline for mixed-indel traces.
- Add an internal sequencing primer when neither PCR primer gives a preferred read.
- Use whole-genome `isPcr` with `maxSize=5000`, `minPerfect=15`, and `minGood=15`.
- Require exactly one expected genomic product for a normal specificity pass.
- Treat extra primary, alternate, or patch-contig products as findings, not as an automatic pass.

Read [references/design_rules.md](references/design_rules.md) before changing thresholds, interpreting specificity, or giving polymerase/Sanger recommendations.

## Outputs

The script writes:

```text
<prefix>_amplicons.csv
<prefix>_order.csv
<prefix>_primers.fasta
<prefix>_ispcr_query.tsv
```

When `isPcr` runs, the script also writes `<prefix>_ispcr_hits.bed`. If `isPcr` is unavailable, specificity remains marked as not tested.

Use `<prefix>_order.csv` as the order-facing table. It identifies `PCR` and `SEQUENCING_ONLY` primers and includes sequence, length, Tm, GC, hairpin, and homodimer values.

## Interpretation

Use:

```text
Computationally acceptable primer pair; one intended whole-genome isPcr product.
```

Do not use:

```text
Guaranteed locus-specific.
```

`isPcr` is an in-silico screen. Confirm amplification experimentally with a single-band check and sequence the unedited control before relying on edited mixed traces.
