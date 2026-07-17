#!/usr/bin/env python3
"""
Search a reference chromosome for endogenous sequences resembling the Vika
recombinase target site (vox), and rank them by similarity to the wild-type site.

Background
----------
Vika is a tyrosine site-specific recombinase from *Vibrio coralliilyticus* that
recombines a 34 bp pseudo-palindromic target (vox), organised as:

    [ left half-site : 13 nt ][ spacer : 8 nt ][ right half-site : 13 nt ]

Recombination requires the nucleotides immediately flanking the spacer to be
conserved, and requires the spacer itself to be compatible with strand exchange.
This script encodes those requirements as hard constraints, scans a chromosome
for windows that satisfy them, filters out windows that fall too close to genes
(and especially to oncogenes), and ranks the survivors by half-site identity to
the wild-type site.

The intended use is nominating a small number of candidate loci for experimental
validation, not making claims from sequence alone.

Usage
-----
    # Run the synthetic demo (no downloads, no reference genome needed)
    python make_demo_data.py
    python vika_site_search.py --fasta data/demo/demo_chr.fa \
                               --annotation data/demo/demo_genes.tsv \
                               --out demo_hits.csv

    # Run against a real chromosome
    python vika_site_search.py --fasta chr9.fa --chrom chr9 \
                               --annotation refGene.txt.gz \
                               --oncogene-list cancerGeneList.tsv \
                               --out hits.csv

See README.md for how to obtain the reference and annotation inputs.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import sys
from bisect import bisect_right
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Iterator, Sequence

# ---------------------------------------------------------------------------
# Wild-type target definition
# ---------------------------------------------------------------------------

WT_LEFT = "AATAGGTCTGAGA"   # 13 nt
WT_SPACER = "ACGCCCAT"      # 8 nt
WT_RIGHT = "TCTCAGACGTATT"  # 13 nt
WT_SITE = WT_LEFT + WT_SPACER + WT_RIGHT

LEFT_LEN, SPACER_LEN, RIGHT_LEN = len(WT_LEFT), len(WT_SPACER), len(WT_RIGHT)
SITE_LEN = len(WT_SITE)
assert SITE_LEN == 34

# Positions that must be conserved for recombination to be plausible.
# These are hard filters, not scored features.
LEFT_ANCHOR = "GAGA"    # last 4 nt of the left half-site (abuts the spacer)
RIGHT_ANCHOR = "TCTC"   # first 4 nt of the right half-site (abuts the spacer)
SPACER_FIRST = "A"      # spacer[0]
SPACER_LAST = "AT"      # spacer[-2:]

# The anchor constraints above are positionally fixed, so they can be expressed
# as a single regular expression. Prefiltering with this is exactly equivalent
# to testing every window individually, but is ~3 orders of magnitude faster
# than a per-position Python loop over a whole chromosome.
#   9 free | GAGA | A | 5 free | AT | TCTC | 9 free   = 34 nt
ANCHOR_RE = re.compile(r"(?=(.{9}GAGAA.{5}ATTCTC.{9}))")


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------

@dataclass
class Hit:
    chrom: str
    position: int          # 0-based offset of the first base of the 34mer
    sequence: str
    left: str
    spacer: str
    right: str
    left_matches: int      # identities to WT_LEFT  (max 13)
    right_matches: int     # identities to WT_RIGHT (max 13)
    spacer_matches: int    # identities to WT_SPACER (max 8)
    score: int             # left_matches + right_matches (max 26)


# ---------------------------------------------------------------------------
# Sequence I/O
# ---------------------------------------------------------------------------

def read_fasta(path: Path, uppercase: bool) -> str:
    """Read a single-sequence FASTA (plain or gzipped) into one string.

    UCSC chromosome FASTA files are *soft-masked*: interspersed and low-complexity
    repeats are written in lowercase. Roughly 45% of human chr9 is lowercase.
    Whether those regions are searched is therefore governed entirely by the
    `uppercase` flag here -- see --repeat-masking in the CLI and the discussion
    in README.md. This is not a cosmetic detail; it changes the result set.
    """
    opener = gzip.open if path.suffix == ".gz" else open
    chunks: list[str] = []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            chunks.append(line.strip())
    seq = "".join(chunks)
    return seq.upper() if uppercase else seq


# ---------------------------------------------------------------------------
# Gene annotation and exclusion zones
# ---------------------------------------------------------------------------

def read_oncogene_symbols(path: Path) -> set[str]:
    """Read HUGO symbols flagged as oncogene or tumour suppressor.

    Expects an OncoKB-style TSV with 'Hugo Symbol', 'Is Oncogene' and
    'Is Tumor Suppressor Gene' columns. The OncoKB cancer gene list is licensed
    and is deliberately NOT redistributed with this repository; obtain your own
    copy from https://www.oncokb.org/cancer-genes under their terms.
    """
    symbols: set[str] = set()
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("Is Oncogene") == "Yes" or row.get("Is Tumor Suppressor Gene") == "Yes":
                symbols.add(row["Hugo Symbol"])
    return symbols


def read_refgene(path: Path, chrom: str) -> list[tuple[int, int, str]]:
    """Parse a UCSC refGene.txt(.gz) into (start, end, symbol) for one chromosome.

    Column layout (UCSC refGene): 2=chrom, 4=txStart, 5=txEnd, 12=name2 (symbol).
    """
    opener = gzip.open if path.suffix == ".gz" else open
    out: list[tuple[int, int, str]] = []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 13 or f[2] != chrom:
                continue
            out.append((int(f[4]), int(f[5]), f[12]))
    return out


def read_simple_bed(path: Path, chrom: str) -> list[tuple[int, int, str]]:
    """Parse a minimal TSV: chrom<TAB>start<TAB>end<TAB>symbol. Used by the demo."""
    out: list[tuple[int, int, str]] = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] != chrom:
                continue
            out.append((int(f[1]), int(f[2]), f[3]))
    return out


def build_exclusion_zones(
    genes: Sequence[tuple[int, int, str]],
    oncogenes: set[str],
    gene_pad: int,
    onco_pad: int,
) -> list[tuple[int, int]]:
    """Pad each gene interval and merge overlaps into disjoint exclusion zones.

    Padding then merging is what makes the distance criterion correct. The
    original implementation tested proximity to gene *start* and *end* only,
    which let a position sitting deep inside a large gene -- further than the
    padding from both boundaries -- pass the filter. Interval containment is
    handled correctly here by construction.
    """
    padded: list[tuple[int, int]] = []
    for start, end, symbol in genes:
        pad = onco_pad if symbol in oncogenes else gene_pad
        padded.append((max(0, start - pad), end + pad))
    if not padded:
        return []

    padded.sort()
    merged = [padded[0]]
    for lo, hi in padded[1:]:
        last_lo, last_hi = merged[-1]
        if lo <= last_hi:
            merged[-1] = (last_lo, max(last_hi, hi))
        else:
            merged.append((lo, hi))
    return merged


class ExclusionIndex:
    """O(log n) membership test against merged, disjoint intervals."""

    def __init__(self, zones: list[tuple[int, int]]):
        self._starts = [z[0] for z in zones]
        self._ends = [z[1] for z in zones]

    def contains(self, pos: int) -> bool:
        i = bisect_right(self._starts, pos) - 1
        return i >= 0 and pos <= self._ends[i]


# ---------------------------------------------------------------------------
# Search
# ---------------------------------------------------------------------------

def identities(a: str, b: str) -> int:
    return sum(1 for x, y in zip(a, b) if x == y)


def scan(
    seq: str,
    chrom: str,
    exclusions: ExclusionIndex | None,
    max_left_mm: int,
    max_right_mm: int,
    max_spacer_mm: int,
) -> Iterator[Hit]:
    """Yield every window satisfying the anchor constraints and mismatch ceilings."""
    for m in ANCHOR_RE.finditer(seq):
        pos = m.start()
        window = m.group(1)

        if "N" in window or "n" in window:
            continue
        if exclusions is not None and exclusions.contains(pos):
            continue

        left = window[:LEFT_LEN]
        spacer = window[LEFT_LEN:LEFT_LEN + SPACER_LEN]
        right = window[LEFT_LEN + SPACER_LEN:]

        lm = identities(left, WT_LEFT)
        rm = identities(right, WT_RIGHT)
        sm = identities(spacer, WT_SPACER)

        # Mismatch ceilings from the search specification (see docs/design_rationale.md).
        if (LEFT_LEN - lm) > max_left_mm:
            continue
        if (RIGHT_LEN - rm) > max_right_mm:
            continue
        if (SPACER_LEN - sm) > max_spacer_mm:
            continue

        yield Hit(
            chrom=chrom,
            position=pos,
            sequence=window,
            left=left,
            spacer=spacer,
            right=right,
            left_matches=lm,
            right_matches=rm,
            spacer_matches=sm,
            score=lm + rm,
        )


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        description="Find and rank vox-like Vika recombinase target sites in a chromosome.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--fasta", type=Path, required=True,
                   help="Single-chromosome FASTA (.fa or .fa.gz).")
    p.add_argument("--chrom", default="demo_chr",
                   help="Chromosome name, used to filter the annotation and label output.")
    p.add_argument("--annotation", type=Path,
                   help="UCSC refGene.txt(.gz), or a demo TSV of chrom/start/end/symbol. "
                        "Omit to skip gene-distance filtering.")
    p.add_argument("--oncogene-list", type=Path,
                   help="OncoKB-style TSV. Not redistributed; see README. "
                        "Omit to treat all genes with --gene-pad.")
    p.add_argument("--gene-pad", type=int, default=50_000,
                   help="Minimum distance (bp) from any annotated gene.")
    p.add_argument("--onco-pad", type=int, default=300_000,
                   help="Minimum distance (bp) from any oncogene or tumour suppressor.")
    p.add_argument("--max-left-mismatches", type=int, default=4)
    p.add_argument("--max-right-mismatches", type=int, default=9)
    p.add_argument("--max-spacer-mismatches", type=int, default=5)
    p.add_argument("--repeat-masking", choices=["skip", "include"], default="skip",
                   help="'skip' searches only unmasked (uppercase) sequence, reproducing the "
                        "original behaviour. 'include' searches soft-masked repeats too. "
                        "This materially changes the results -- read the README.")
    p.add_argument("--top", type=int, default=0,
                   help="Report only the N highest-scoring hits (0 = all).")
    p.add_argument("--out", type=Path, default=Path("hits.csv"),
                   help="Output CSV path.")
    args = p.parse_args(argv)

    uppercase = args.repeat_masking == "include"
    print(f"[1/4] Reading {args.fasta} ...", file=sys.stderr)
    seq = read_fasta(args.fasta, uppercase=uppercase)
    print(f"      {len(seq):,} bp", file=sys.stderr)
    if args.repeat_masking == "skip":
        lower = sum(1 for c in seq if c.islower())
        print(f"      soft-masked (skipped): {lower:,} bp ({100 * lower / max(1, len(seq)):.1f}%)",
              file=sys.stderr)

    exclusions = None
    if args.annotation:
        print(f"[2/4] Reading annotation {args.annotation} ...", file=sys.stderr)
        if "refGene" in args.annotation.name or args.annotation.suffix == ".gz":
            genes = read_refgene(args.annotation, args.chrom)
        else:
            genes = read_simple_bed(args.annotation, args.chrom)
        oncogenes = read_oncogene_symbols(args.oncogene_list) if args.oncogene_list else set()
        n_onco = sum(1 for _, _, s in genes if s in oncogenes)
        print(f"      {len(genes):,} genes on {args.chrom} ({n_onco:,} cancer-associated)",
              file=sys.stderr)
        zones = build_exclusion_zones(genes, oncogenes, args.gene_pad, args.onco_pad)
        excluded_bp = sum(hi - lo for lo, hi in zones)
        print(f"      {len(zones):,} merged exclusion zones covering {excluded_bp:,} bp",
              file=sys.stderr)
        exclusions = ExclusionIndex(zones)
    else:
        print("[2/4] No annotation supplied -- gene-distance filter disabled.", file=sys.stderr)

    print("[3/4] Scanning ...", file=sys.stderr)
    hits = list(scan(seq, args.chrom, exclusions,
                     args.max_left_mismatches,
                     args.max_right_mismatches,
                     args.max_spacer_mismatches))
    hits.sort(key=lambda h: (-h.score, h.position))
    if args.top:
        hits = hits[:args.top]

    print(f"[4/4] {len(hits)} site(s) passed. Writing {args.out}", file=sys.stderr)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(asdict(hits[0]).keys()) if hits
                           else [f.name for f in Hit.__dataclass_fields__.values()])
        w.writeheader()
        for h in hits:
            w.writerow(asdict(h))

    for h in hits[:10]:
        print(f"  {h.chrom}:{h.position:<12} score={h.score:>2}/26  "
              f"L={h.left_matches:>2}/13 R={h.right_matches:>2}/13 S={h.spacer_matches}/8  "
              f"{h.left}|{h.spacer}|{h.right}", file=sys.stderr)
    print(f"  wild-type reference:            {WT_LEFT}|{WT_SPACER}|{WT_RIGHT}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
