import classify_codon_edits as cce

# 5' UTR: 1-3 | CDS: 4-15 (ATG AAA TAG ... ) | 3' UTR: 16-18
#            1  4  7  10 13 16
SEQ = "CCAATGAAAGAATAGACA"
CDS = (4, 15)


def test_codon_table_is_standard():
    assert len(cce.CODON_TABLE) == 64
    assert cce.translate_codon("ATG") == "M"
    assert cce.translate_codon("TGG") == "W"
    assert {c for c, aa in cce.CODON_TABLE.items() if aa == "*"} == {"TAA", "TAG", "TGA"}
    assert cce.translate_codon("ANG") == "X"


def classify(pos):
    return cce.classify_site(SEQ, *CDS, pos)


def test_utr_sites():
    assert classify(3)["consequence"] == "5_prime_UTR_variant"
    assert classify(18)["consequence"] == "3_prime_UTR_variant"


def test_start_lost():
    row = classify(4)
    assert (row["ref_codon"], row["alt_codon"]) == ("ATG", "GTG")
    assert row["consequence"] == "start_lost"


def test_missense_and_synonymous():
    # AAA (K): position 1 -> GAA (E), position 3 -> AAG (K)
    assert classify(7)["consequence"] == "missense_variant"
    assert classify(7)["hgvs_p"] == "p.K2E"
    assert classify(9)["consequence"] == "synonymous_variant"
    assert classify(9)["hgvs_p"] == "p.K2="


def test_stop_lost():
    row = classify(14)  # TAG -> TGG
    assert row["consequence"] == "stop_lost"
    assert row["hgvs_p"] == "p.*4W"


def test_reported_position_is_the_edited_base():
    # The 2023 script reported the middle base of each mutated codon.
    row = classify(9)
    assert row["position"] == 9
    assert row["cds_position"] == 6
    assert row["codon_position"] == 3


def test_ref_mismatch_is_flagged():
    row = classify(10)  # G of GAA, not A
    assert row["ref_ok"] is False
    assert row["consequence"] == "no_sequence_alteration"


def test_sites_sharing_a_codon(tmp_path):
    rows = cce.classify_transcript("tx1", SEQ, *CDS, [7, 8, 9, 17])
    by_pos = {r["position"]: r for r in rows}
    assert by_pos[7]["sites_in_codon"] == 3
    assert by_pos[17]["sites_in_codon"] == ""


def test_end_to_end(tmp_path):
    (tmp_path / "tx.fa").write_text(">tx1 description\nCCAATGAAA\nGAATAGACA\n>tx2\nAAAA\n")
    (tmp_path / "cds.csv").write_text("transcript_id,start,end\ntx1,4,15\n")
    (tmp_path / "sites.tsv").write_text("tx1\t7\ntx1\t9\ntx2\t1\ntx3\t5\n")
    out = tmp_path / "out.tsv"
    args = ["--fasta", str(tmp_path / "tx.fa"), "--cds", str(tmp_path / "cds.csv")]
    args += ["--sites", str(tmp_path / "sites.tsv"), "-o", str(out)]
    assert cce.main(args) == 0
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == cce.OUTPUT_COLUMNS
    assert len(lines) == 3  # tx2 has no CDS, tx3 is not in the FASTA
    assert "missense_variant" in lines[1]
