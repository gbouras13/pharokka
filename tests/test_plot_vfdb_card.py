"""Unit tests for the VFDB/CARD check in ``pharokka.plot``."""

from Bio.SeqFeature import SeqFeature

from pharokka.plot import has_vfdb_or_card_hit


class TestHasVfdbOrCardHit:
    def test_vfdb_hit(self):
        cds = SeqFeature(
            type="CDS", qualifiers={"phrog": ["34335"], "vfdb_short_name": ["cheY"]}
        )
        assert has_vfdb_or_card_hit(cds)

    def test_card_hit(self):
        cds = SeqFeature(
            type="CDS",
            qualifiers={
                "phrog": ["No_PHROG"],
                "AMR_Gene_Family": ["TEM beta-lactamase"],
            },
        )
        assert has_vfdb_or_card_hit(cds)

    def test_phrog_hit_only(self):
        cds = SeqFeature(type="CDS", qualifiers={"phrog": ["34335"]})
        assert not has_vfdb_or_card_hit(cds)
