# Primer and Sanger Rules

## Coordinates

Treat `position` as a one-based genomic cut coordinate. Resolve any other coordinate convention before running the pipeline.

```text
protospacer coordinate != necessarily Cas9 cut coordinate
```

## PCR primer defaults

- Length: 20-26 nt
- Tm: 59-65 C; optimum 62 C
- GC: 40-65%
- Product: 400-2,500 bp by default
- Avoid long homopolymers and strong 3' complementarity
- Review Primer3 hairpin, homodimer, and heterodimer values

For Agilent Herculase II Fusion DNA Polymerase, start with the manufacturer's current reaction recipe. A practical first annealing gradient is centered near the lower primer Tm. Choose extension time from the current product manual and amplicon length; do not preserve an old extension rule when the formulation or thermocycler differs.

## Sanger geometry

Measure from the sequencing primer 3' end to the cut, not from the amplicon boundary.

```text
poor/borderline       preferred read zone
primer ---> |----|================================>
            0   150 bp                         700 bp
```

- Preferred: 150-700 bp
- Borderline: 100-149 bp
- Too close by default: under 100 bp
- Too far for a dependable single read by default: over 700 bp

For mixed CRISPR indels, prefer 200-500 bp of high-quality pre-cut sequence when practical. Sequence both directions when an edit decision is important or the trace is difficult to deconvolve.

## Shared amplicons

Combine adjacent guides only when every site has a usable read direction or receives an internal sequencing primer.

```text
PCR F ---> g1 -------- g2 -------- g3 <--- PCR R
            F read       internal?      R read
```

Avoid forcing all guides into one long product merely to reduce primer count. A shorter, clean assay is usually more valuable than one fewer PCR pair.

## Specificity

Run UCSC `isPcr` against the exact assembly FASTA:

```text
maxSize=5000
minPerfect=15
minGood=15
```

Interpretation:

- one expected product: computational specificity pass,
- multiple products: review all products and redesign when plausible competing products exist,
- zero products: coordinate/reference mismatch, primer orientation problem, or an invalid pair,
- not tested: do not describe the pair as genome-specific.

An internal sequencing primer is used inside a locus-specific PCR product. Confirm that it has one exact binding site in the expected amplicon and, when possible, pair it with the opposite PCR primer in `isPcr`.

