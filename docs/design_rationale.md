# Design rationale

This document records *why* the search is specified the way it is. The criteria below
were written before any code existed, as a natural-language specification handed to
Cursor; the implementation is downstream of them.

## Objective

Find an endogenous human sequence that the Vika recombinase could plausibly act on, at a
locus where installing a landing pad is unlikely to cause trouble. The output is a
shortlist for experimental validation — a transient recombination assay first, then
confirmation at the endogenous locus.

## Target architecture

The wild-type *vox* site is 34 bp:

```
AATAGGTCTGAGA  ACGCCCAT  TCTCAGACGTATT
└─ left 13 ─┘  └spacer┘  └─ right 13 ─┘
```

The left and right half-sites are inverted repeats flanking a central spacer. Two Vika
monomers bind the half-sites; strand exchange happens across the spacer.

## Hard constraints (filters)

A window is discarded outright if any of these fail. They are not scored, because a site
that breaks them is not a weaker site — it is not a site.

| Constraint | Position | Rationale |
| --- | --- | --- |
| `GAGA` | left half-site, nt 10–13 | Abuts the spacer; contacts the recombinase at the catalytic interface. Substitutions here are poorly tolerated. |
| `TCTC` | right half-site, nt 1–4 | The inverted-repeat counterpart of the above, same reasoning. |
| `A` | spacer nt 1 | Spacer identity governs strand exchange and heteroduplex resolution. |
| `AT` | spacer nt 7–8 | As above. |
| Fixed lengths | 13 / 8 / 13 | Spacer length determines the geometry of the synaptic complex. Indels are not tolerated, so only fixed-length windows are considered. |

Consequence: only windows matching `.{9}GAGAA.{5}ATTCTC.{9}` can pass. The implementation
uses that pattern as a prefilter — equivalent to testing every position, ~3 orders of
magnitude faster.

## Soft constraints (mismatch ceilings)

| Region | Max mismatches | Rationale |
| --- | --- | --- |
| Left half-site | 4 of 13 | Tolerant, but half-site recognition still has to hold. |
| Right half-site | 9 of 13 | Deliberately permissive. Vika half-sites are known to tolerate asymmetric degeneracy, and the intent is to nominate broadly and let the assay decide. |
| Spacer | 5 of 8 | Only the anchored positions are essential. |

These ceilings are asymmetric on purpose. Symmetric thresholds would either over-filter
the right half-site or admit implausible left half-sites.

## Ranking

`score = left_matches + right_matches` (max 26). Flat, unweighted, positional identity to
wild-type.

This is a crude proxy and is meant to be. Anything more sophisticated — position weights,
a substitution matrix, an energy model — would need binding or activity data that does not
exist for this system at the required resolution. Inventing weights would produce a
ranking that *looks* principled while encoding nothing but guesswork. A flat count is
honest about what it knows.

The spacer is scored but does not contribute to `score`, since its anchored positions are
already enforced as hard constraints and the remainder carries little information about
half-site recognition.

## Genomic context filters

A candidate site is useless if integrating there causes a problem.

- **≥50 kb from any annotated gene.** Distance from RefSeq transcript boundaries. Aims to
  avoid disrupting coding sequence or proximal regulatory elements.
- **≥300 kb from any oncogene or tumour suppressor.** A much wider berth, because
  insertional activation of a proto-oncogene is the specific catastrophic failure mode
  that gene-therapy vectors are known to cause. Cancer-gene status is taken from the
  OncoKB cancer gene list (oncogene or tumour suppressor flag).

Implementation note: the correct way to apply a distance criterion is to pad each gene
interval by the required distance, merge the padded intervals, and test whether a position
falls inside any of them. Testing distance to gene *start* and *end* separately is not
equivalent — it lets positions deep inside large genes pass. The original implementation
had this defect; this one does not.

## What this does not consider

Chromatin accessibility, replication timing, TAD boundaries, enhancer annotations,
segmental duplications, and copy-number variability. DNase hypersensitivity and segdup
tracks were downloaded during exploratory work but never integrated. A site passing this
filter is a hypothesis, not a safe harbour.

## Provenance

The specification above was written first, then implemented with Cursor. The
implementation ran without error and produced plausible output — while silently searching
only ~61% of the eligible windows, because the reference FASTA is soft-masked and the
generated code compared against uppercase literals. See the README for the measurement.

That failure is worth recording rather than quietly fixing. It did not surface as a bug
report, a stack trace, or an implausible result; it surfaced only by asking whether the
number of hits was consistent with what the chromosome should contain. Code that runs
clean and answers the wrong question is the characteristic risk of generating analysis
from a natural-language spec, and the only defence is knowing the data well enough to
predict roughly what the answer should look like before you get it.
