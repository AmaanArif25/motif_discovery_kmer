import unittest
from profile_kmer import (
    consensus_sequence,
    gibbs_sampler,
    greedy_motif_search,
    parse_matrix_lines,
    profile_most_probable_kmer,
    reverse_complement,
    scan_best_hit,
)


class TestMotifDiscoveryPipeline(unittest.TestCase):
    def test_stepik_benchmarks(self):
        p1 = parse_matrix_lines([
            "0.2 0.2 0.3 0.2 0.3",
            "0.4 0.3 0.1 0.5 0.1",
            "0.3 0.3 0.5 0.2 0.4",
            "0.1 0.2 0.1 0.1 0.2",
        ])
        self.assertEqual(
            profile_most_probable_kmer("ACCTGTTTATTGCCTAAGTTCCGAACAAACCCAATATAGCCCGAGGGCCT", 5, p1),
            "CCGAG",
        )

    def test_reverse_complement_scanning(self):
        # Motif is 'ACGGGGATTACC'; its reverse complement is 'GGTAATCCCCGT'
        profile = {
            "A":,
            "C":,
            "G":,
            "T":,
        }
        # Embedded only on the reverse (-) strand
        seq = "TTTTTTGGTAATCCCCGTTTTTT"
        hit = scan_best_hit(
            seq, k=12, profile=profile, use_log_odds=True, pseudocount=0.1, double_stranded=True
        )
        self.assertEqual(hit.strand, "-")
        self.assertEqual(hit.kmer, "ACGGGGATTACC")
        self.assertEqual(hit.genomic_seq, "GGTAATCCCCGT")
        self.assertEqual(hit.position, 6)

    def test_de_novo_discovery_double_stranded(self):
        # Implant 'TATAAT' (Pribnow box) on mixed + and - strands
        planted_motif = "TATAAT"
        seqs = [
            "GCGCGCGC" + planted_motif + "GCGCGC",  # + strand
            "CGCGCGCG" + reverse_complement(planted_motif) + "CGCGCG",  # - strand
            "ATATGCGC" + planted_motif + "CGCGCG",  # + strand
            "GCGCATAT" + reverse_complement(planted_motif) + "GCGCGC",  # - strand
        ]

        greedy_hits, _ = greedy_motif_search(seqs, k=6, pseudocount=1.0, double_stranded=True)
        self.assertEqual(consensus_sequence([h.kmer for h in greedy_hits]), planted_motif)

        gibbs_hits, _ = gibbs_sampler(
            seqs, k=6, iterations=400, restarts=10, pseudocount=1.0, double_stranded=True, seed=42
        )
        self.assertEqual(consensus_sequence([h.kmer for h in gibbs_hits]), planted_motif)


if __name__ == "__main__":
    unittest.main()
