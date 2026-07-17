#!/usr/bin/env python3
"""
Generate synthetic demo data so the search can be run end-to-end without a
reference genome and without any unpublished sequence.

Produces:
    data/demo/demo_chr.fa     2 Mb of random sequence with planted vox-like sites,
                              a soft-masked "repeat" block, and a run of Ns
    data/demo/demo_genes.tsv  synthetic gene annotation (chrom/start/end/symbol)
    data/demo/demo_oncogenes.tsv  OncoKB-shaped stub naming two synthetic genes

Nothing here corresponds to any real locus. The planted sites exist purely so
the ranking, the exclusion filter and the soft-masking behaviour are all
observable in the demo output.
"""

from __future__ import annotations

import random
from pathlib import Path

WT_LEFT = "AATAGGTCTGAGA"
WT_SPACER = "ACGCCCAT"
WT_RIGHT = "TCTCAGACGTATT"

OUT = Path("data/demo")
CHROM = "demo_chr"
LENGTH = 2_000_000
SEED = 20260716


def mutate(seq: str, n: int, rng: random.Random, frozen: set[int]) -> str:
    """Introduce n substitutions, never touching frozen positions."""
    s = list(seq)
    choices = [i for i in range(len(s)) if i not in frozen]
    for i in rng.sample(choices, min(n, len(choices))):
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def make_site(left_mm: int, right_mm: int, spacer_mm: int, rng: random.Random) -> str:
    # Frozen: the anchors that must stay conserved for the site to be found at all.
    left = mutate(WT_LEFT, left_mm, rng, frozen={9, 10, 11, 12})
    spacer = mutate(WT_SPACER, spacer_mm, rng, frozen={0, 6, 7})
    right = mutate(WT_RIGHT, right_mm, rng, frozen={0, 1, 2, 3})
    return left + spacer + right


def main() -> None:
    rng = random.Random(SEED)
    OUT.mkdir(parents=True, exist_ok=True)

    seq = [rng.choice("ACGT") for _ in range(LENGTH)]

    # Plant sites of decreasing similarity at known offsets.
    plan = [
        (150_000, 0, 0, 0),   # perfect site, in a gene-free region -> should rank first
        (400_000, 2, 3, 1),
        (700_000, 3, 6, 2),
        (1_150_000, 1, 2, 1),  # good site, but sits inside an oncogene zone -> filtered out
        (1_600_000, 4, 8, 4),
    ]
    for pos, lmm, rmm, smm in plan:
        site = make_site(lmm, rmm, smm, rng)
        seq[pos:pos + len(site)] = list(site)

    # A soft-masked "repeat" block containing a strong site. With the default
    # --repeat-masking skip this site is invisible; with 'include' it appears.
    # This is the demo's illustration of the soft-masking issue described in the README.
    rep_start = 550_000
    rep = [c.lower() for c in seq[rep_start:rep_start + 60_000]]
    masked_site = make_site(1, 1, 0, rng).lower()
    rep[5_000:5_000 + len(masked_site)] = list(masked_site)
    seq[rep_start:rep_start + 60_000] = rep

    # A telomere-like run of Ns.
    seq[:10_000] = list("N" * 10_000)

    fasta = OUT / "demo_chr.fa"
    with open(fasta, "w") as fh:
        fh.write(f">{CHROM} synthetic demo sequence -- not a real locus\n")
        s = "".join(seq)
        for i in range(0, len(s), 60):
            fh.write(s[i:i + 60] + "\n")

    genes = [
        (CHROM, 300_000, 340_000, "DEMOG1"),
        (CHROM, 1_100_000, 1_200_000, "DEMOONC1"),   # oncogene: 300 kb pad swallows the 1.15 Mb site
        (CHROM, 1_640_000, 1_660_000, "DEMOG2"),     # 50 kb pad reaches the 1.6 Mb site
        (CHROM, 1_900_000, 1_950_000, "DEMOTSG1"),
    ]
    with open(OUT / "demo_genes.tsv", "w") as fh:
        fh.write(f"#chrom\tstart\tend\tsymbol\n")
        for g in genes:
            fh.write("\t".join(map(str, g)) + "\n")

    with open(OUT / "demo_oncogenes.tsv", "w") as fh:
        fh.write("Hugo Symbol\tIs Oncogene\tIs Tumor Suppressor Gene\n")
        fh.write("DEMOONC1\tYes\tNo\n")
        fh.write("DEMOTSG1\tNo\tYes\n")

    print(f"Wrote {fasta} ({LENGTH:,} bp) and annotation stubs to {OUT}/")
    print("Now run:")
    print("  python vika_site_search.py --fasta data/demo/demo_chr.fa --chrom demo_chr \\")
    print("      --annotation data/demo/demo_genes.tsv \\")
    print("      --oncogene-list data/demo/demo_oncogenes.tsv --out demo_hits.csv")


if __name__ == "__main__":
    main()
