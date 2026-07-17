# vika-site-search

Search a reference chromosome for endogenous sequences resembling the **vox** target
site of the Vika recombinase, and rank them by similarity to the wild-type site.

The goal is to nominate a small number of candidate loci for experimental validation.
Sequence similarity is a hypothesis generator here, not evidence — every claim about a
site's usability comes from the bench, not from this script.

## Background

Vika is a tyrosine site-specific recombinase from *Vibrio coralliilyticus*. Its target,
*vox*, is a 34 bp pseudo-palindrome:

```
AATAGGTCTGAGA  ACGCCCAT  TCTCAGACGTATT
└─ left 13 ─┘  └spacer┘  └─ right 13 ─┘
```

Two constraints drive the search:

1. **The nucleotides flanking the spacer must be conserved.** The last 4 nt of the left
   half-site (`GAGA`) and the first 4 nt of the right half-site (`TCTC`) contact the
   recombinase at the catalytic interface. The spacer's first base (`A`) and last two
   (`AT`) are likewise held fixed. These are hard filters — a window failing any of them
   is discarded, regardless of how well the rest matches.
2. **The remaining positions tolerate mismatches**, asymmetrically, and are scored rather
   than filtered. Half-site identity to wild-type is the ranking signal.

Candidate sites are then required to sit far from genes, and much further from
cancer-associated genes, so that an integration event is unlikely to perturb anything
consequential.

See [`docs/design_rationale.md`](docs/design_rationale.md) for the reasoning behind each
criterion.

## Install

No third-party dependencies. The search uses only the Python standard library.

```bash
git clone https://github.com/<user>/vika-site-search.git
cd vika-site-search          # Python 3.10+
```

Running the test suite additionally needs `pytest`.

## Quick start — synthetic demo

The demo needs no reference genome and no downloads:

```bash
python make_demo_data.py
python vika_site_search.py \
    --fasta data/demo/demo_chr.fa \
    --chrom demo_chr \
    --annotation data/demo/demo_genes.tsv \
    --oncogene-list data/demo/demo_oncogenes.tsv \
    --out demo_hits.csv
```

`make_demo_data.py` builds 2 Mb of random sequence with vox-like sites planted at known
offsets, a soft-masked block, and a run of Ns. Nothing in it corresponds to a real locus.
It exists so the ranking, the exclusion filter, and the repeat-masking behaviour are all
observable without touching real data.

## Running against a real chromosome

Inputs are not redistributed here. Fetch them yourself:

```bash
# Reference chromosome (UCSC, hg38)
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr9.fa.gz

# Gene annotation (UCSC RefSeq)
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refGene.txt.gz
```

The **OncoKB cancer gene list** is *licensed* and is deliberately not included in this
repository. Obtain your own copy from <https://www.oncokb.org/cancer-genes> under their
terms, then:

```bash
python vika_site_search.py \
    --fasta chr9.fa.gz --chrom chr9 \
    --annotation refGene.txt.gz \
    --oncogene-list cancerGeneList.tsv \
    --gene-pad 50000 --onco-pad 300000 \
    --top 20 --out chr9_hits.csv
```

`--oncogene-list` is optional; without it every gene is padded with `--gene-pad`.

## What you can and cannot reproduce from this repository

Being direct about this, because two of the three inputs are public and one is not.

- **The demo reproduces exactly.** It needs nothing but this repository and Python.
- **The chromosome 9 analysis does not reproduce exactly**, for two reasons:
  1. **OncoKB is licensed.** The cancer gene list is not redistributable, so it is not here. Without it the 300 kb oncogene padding cannot be applied and the surviving site list differs. You need your own OncoKB account to match the published criteria.
  2. **This code is a corrected rewrite.** It is not the code that produced the original result. Correct interval containment rejects sites the original admitted; enforced mismatch ceilings change the set again; and `--repeat-masking` is now an explicit choice rather than an accident. See Provenance below. Running this against chr9 answers *"what do these criteria select?"*, not *"what did the original script output?"*

The reference genome and RefSeq annotation are omitted only because they are large and re-downloadable byte-for-byte from UCSC — see the commands above. That part is reproducible.

Candidate loci are deliberately absent from this repository. The method is here; the findings are not.

## ⚠️ Soft-masking materially changes the results

UCSC chromosome FASTA files are **soft-masked**: interspersed and low-complexity repeats
are written in lowercase. About **45% of human chr9 is lowercase.**

Any implementation that compares against uppercase literals will therefore skip every
repeat-masked window *silently* — no error, no warning, the sites simply never appear.
Measured on hg38 chr9, at the anchor constraints above:

| Windows matching the conserved anchors | Count |
| --- | --- |
| Uppercase-only (`--repeat-masking skip`) | 38 |
| Case-insensitive (`--repeat-masking include`) | 62 |
| Skipped as soft-masked | **24 (38.7%)** |

This tool makes the choice explicit rather than accidental:

- `--repeat-masking skip` **(default)** — search unmasked sequence only. Excluding
  repetitive regions is usually *desirable* for a genomic safe harbour: repeats
  complicate targeting, mapping, and long-term expression stability. This is also the
  behaviour of the original implementation, so it is the default for reproducibility.
- `--repeat-masking include` — search everything, and let the gene-distance filter and
  downstream validation do the excluding.

The demo reproduces the effect: a score-24 site sits inside the synthetic repeat block
and is invisible under `skip`, but ranks second under `include`.

**If you are reproducing published results, state which mode was used.** "We searched
chr9 for vox-like sites" is not sufficient to describe either mode.

## Output

CSV, one row per surviving window, sorted by score descending:

| Column | Meaning |
| --- | --- |
| `chrom`, `position` | 0-based offset of the first base of the 34mer |
| `sequence`, `left`, `spacer`, `right` | the window and its decomposition |
| `left_matches`, `right_matches` | identities to wild-type half-sites (max 13 each) |
| `spacer_matches` | identities to the wild-type spacer (max 8) |
| `score` | `left_matches + right_matches`, max 26 |

Scoring is deliberately flat: each half-site identity counts once. An earlier version
multiplied the total by 2, which changes nothing about the ranking. If you want to weight
positions by their contribution to binding, that belongs in a substitution matrix, not a
scalar — and would need data this script doesn't have.

## Known limitations

- **Forward strand only.** The site is pseudo-palindromic, so a reverse-strand instance
  appears as its own reverse complement rather than as a match to the given pattern.
  Scanning both strands would be a genuine extension.
- **Sequence, not chromatin.** Accessibility, replication timing, and TAD structure all
  matter for a real safe harbour and none are considered. DNase and segdup tracks were
  downloaded during exploratory work but never wired in.
- **Annotation-bound.** "Distance from a gene" means distance from a RefSeq transcript.
  Unannotated regulatory elements are invisible to this filter.
- **Naive scoring.** Positional identity to wild-type is a crude proxy for recombination
  efficiency. It ranks candidates; it does not predict activity.
- **Single chromosome per run.** Scaling to a whole genome means looping over
  chromosomes, which is not implemented.

## Provenance

The first working version was drafted with [Cursor](https://cursor.com) from the natural-language
specification preserved in [`docs/design_rationale.md`](docs/design_rationale.md). This
repository is a rewrite of that draft: corrected, documented, and given a reproducible
demo. Three substantive defects present in the original are worth naming, since all are
characteristic of AI-drafted analysis code that runs without error:

1. **Soft-masking was handled implicitly.** The reference FASTA is soft-masked and the
   generated code compared against uppercase literals, so any window whose conserved
   anchors fell in a repeat was silently invisible. On hg38 chr9 this removed 24 of 62
   anchor-matching windows — 38.7% of the search space. Now an explicit flag.
2. **The gene-distance filter tested proximity to gene boundaries only**, so a position
   deep inside a large gene — further than the padding from both its start and its end —
   passed the filter. Several such positions were admitted on chr9, each sitting inside a
   gene of 300 kb or more, in direct violation of the stated distance criterion. Now
   handled by padding and merging intervals, which makes containment correct by
   construction.
3. **Lowercase silently corrupted the scores.** A window can pass the anchor checks with
   uppercase anchors while still containing lowercase bases elsewhere. Those bases can
   never equal the uppercase reference, so each was counted as a mismatch and the site was
   under-scored — one chr9 window was understated by 8 points, enough to move it seven
   places down the ranking. Normalising case at read time fixes this, and makes the
   masking decision explicit rather than emergent.

None raised an exception. None produced implausible output. All three required knowing the
data to notice, and the second and third were found only by re-deriving the result set from
scratch and asking why the numbers disagreed.

## License

MIT — see [LICENSE](LICENSE). Developed at the Medical Systems Biology group, TU Dresden.
