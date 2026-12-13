# sanger-amplicon-primer-design

A [Claude skill](https://docs.claude.com/en/docs/agents-and-tools/agent-skills/overview) for designing and validating genomic PCR amplicons and Sanger sequencing primers around CRISPR sgRNA cut sites.

Given sgRNA cut coordinates on any human, mouse or custom reference, it groups nearby cut sites into shared amplicons, computes primer Tm / GC / secondary structure, checks Sanger read distance, adds internal sequencing primers where needed, screens whole-genome PCR specificity with UCSC `isPcr`, and emits an order-ready primer table.

## Layout

| Path | Contents |
|---|---|
| `SKILL.md` | Skill definition: required inputs, workflow, design rules, interpretation |
| `scripts/design_sanger_amplicons.py` | Amplicon and primer design pipeline |
| `references/design_rules.md` | Thresholds, specificity interpretation, polymerase/Sanger guidance |
| `requirements.txt` | Python dependencies |

## Requirements

- Python 3 with `primer3-py==2.3.0` (`pip install -r requirements.txt`)
- A reference FASTA with a matching `.fai` index
- UCSC `isPcr` on `PATH` or passed via `--ispcr` (optional; without it, specificity is marked **not tested**)

## Usage

```bash
python3 scripts/design_sanger_amplicons.py \
  --guides guides.csv \
  --reference /path/to/assembly.genome.fa \
  --output-prefix output/locus \
  --ispcr /path/to/isPcr
```

Guide table (`chrom` may be omitted when `--chrom` is given):

```csv
guide,chrom,position
g1,chr11,35177891
g2,chr11,35178088
```

`position` is the **one-based Cas9 cut coordinate**, not a protospacer start. Resolve ambiguous design-tool coordinates against the stated assembly before running.

## Outputs

`<prefix>_amplicons.csv`, `<prefix>_order.csv`, `<prefix>_primers.fasta`, `<prefix>_ispcr_query.tsv`, and `<prefix>_ispcr_hits.bed` when `isPcr` runs. Use `<prefix>_order.csv` as the order-facing table.

## Scope

`isPcr` is an in-silico screen. A pass means *computationally acceptable, one intended whole-genome product* — not guaranteed locus specificity. Confirm amplification experimentally with a single-band check, and sequence the unedited control before interpreting edited mixed traces.

## Installation as a skill

Clone into your Claude skills directory, or copy the folder into a project's `.claude/skills/`:

```bash
git clone https://github.com/Desmond2296/sanger-amplicon-primer-design.git
```

---

Developed in the [Menger Lab](https://www.gustaveroussy.fr/), Advanced T-cell Therapy team, Gustave Roussy / INSERM U1356 / Université Paris-Saclay.

## License

Copyright (C) 2026 Jian Cheng Chan, Menger Lab, Gustave Roussy.

Licensed under the **GNU Affero General Public License v3.0** (see [`LICENSE`](LICENSE)).
Any modified version — including one made available over a network as a service — must be released in full under the same license.
