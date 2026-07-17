"""Tests for the vox-like site search.

Run with:  python -m pytest tests/ -v
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from vika_site_search import (  # noqa: E402
    WT_LEFT, WT_SPACER, WT_RIGHT, WT_SITE,
    ANCHOR_RE, ExclusionIndex, build_exclusion_zones, identities, scan,
)


def _pad(seq: str, flank: str = "T") -> str:
    """Embed a site in inert flanking sequence that cannot itself match."""
    return flank * 50 + seq + flank * 50


class TestAnchors:
    def test_wildtype_site_matches(self):
        assert ANCHOR_RE.search(WT_SITE) is not None

    def test_site_length_is_34(self):
        assert len(WT_SITE) == 34
        assert (len(WT_LEFT), len(WT_SPACER), len(WT_RIGHT)) == (13, 8, 13)

    def test_broken_left_anchor_rejected(self):
        # GAGA -> GACA at left half-site positions 10-13
        broken = WT_LEFT[:9] + "GACA" + WT_SPACER + WT_RIGHT
        assert ANCHOR_RE.search(broken) is None

    def test_broken_right_anchor_rejected(self):
        broken = WT_LEFT + WT_SPACER + "TCAC" + WT_RIGHT[4:]
        assert ANCHOR_RE.search(broken) is None

    def test_broken_spacer_first_base_rejected(self):
        broken = WT_LEFT + "C" + WT_SPACER[1:] + WT_RIGHT
        assert ANCHOR_RE.search(broken) is None

    def test_broken_spacer_last_two_rejected(self):
        broken = WT_LEFT + WT_SPACER[:6] + "GG" + WT_RIGHT
        assert ANCHOR_RE.search(broken) is None

    def test_free_positions_tolerate_substitution(self):
        # position 0 of the left half-site is not anchored
        ok = "T" + WT_LEFT[1:] + WT_SPACER + WT_RIGHT
        assert ANCHOR_RE.search(ok) is not None


class TestScan:
    def test_finds_wildtype_and_scores_perfectly(self):
        hits = list(scan(_pad(WT_SITE), "t", None, 13, 13, 8))
        assert len(hits) == 1
        assert hits[0].score == 26
        assert hits[0].left_matches == 13 and hits[0].right_matches == 13
        assert hits[0].position == 50

    def test_n_containing_window_skipped(self):
        withn = WT_LEFT[:5] + "N" + WT_LEFT[6:] + WT_SPACER + WT_RIGHT
        assert list(scan(_pad(withn), "t", None, 13, 13, 8)) == []

    def test_mismatch_ceiling_enforced(self):
        # 5 substitutions in the left half-site, all outside the GAGA anchor
        degenerate = "CCCCC" + WT_LEFT[5:] + WT_SPACER + WT_RIGHT
        assert list(scan(_pad(degenerate), "t", None, 4, 13, 8)) == []   # ceiling 4 -> rejected
        assert len(list(scan(_pad(degenerate), "t", None, 5, 13, 8))) == 1  # ceiling 5 -> kept

    def test_softmasked_site_invisible_when_uppercased_only(self):
        """The bug this repo exists to document.

        A lowercase (soft-masked) site is silently absent from an uppercase-only
        search, and present once case is normalised. No error either way.
        """
        seq = _pad(WT_SITE).lower()
        assert list(scan(seq, "t", None, 13, 13, 8)) == []
        assert len(list(scan(seq.upper(), "t", None, 13, 13, 8))) == 1

    def test_exclusion_zone_filters_hit(self):
        seq = _pad(WT_SITE)
        idx = ExclusionIndex(build_exclusion_zones([(40, 60, "GENE")], set(), 10, 10))
        assert list(scan(seq, "t", idx, 13, 13, 8)) == []


class TestExclusionZones:
    def test_padding_applied(self):
        zones = build_exclusion_zones([(1000, 2000, "G")], set(), gene_pad=100, onco_pad=500)
        assert zones == [(900, 2100)]

    def test_oncogene_gets_wider_pad(self):
        zones = build_exclusion_zones([(10_000, 11_000, "MYC")], {"MYC"},
                                      gene_pad=100, onco_pad=5_000)
        assert zones == [(5_000, 16_000)]

    def test_overlapping_zones_merged(self):
        zones = build_exclusion_zones([(0, 100, "A"), (150, 300, "B")], set(),
                                      gene_pad=50, onco_pad=50)
        assert zones == [(0, 350)]

    def test_position_inside_large_gene_is_excluded(self):
        """Regression test for the containment bug in the original implementation.

        A position in the middle of a 1 Mb gene is >50 kb from both boundaries.
        Boundary-distance logic wrongly admits it; interval containment does not.
        """
        idx = ExclusionIndex(build_exclusion_zones([(0, 1_000_000, "BIG")], set(),
                                                   gene_pad=50_000, onco_pad=50_000))
        assert idx.contains(500_000)
        assert idx.contains(0)
        assert not idx.contains(1_060_000)

    def test_no_genes_means_no_exclusions(self):
        assert build_exclusion_zones([], set(), 1, 1) == []


class TestIdentities:
    def test_counts_positional_matches(self):
        assert identities("ACGT", "ACGT") == 4
        assert identities("ACGT", "AAAA") == 1
        assert identities("ACGT", "TGCA") == 0
