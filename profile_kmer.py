"""Double-Stranded PWM Scanner & De Novo Motif Discovery Pipeline.

Implements:
1. Forward and reverse-complement Position Weight Matrix (PWM) scanning.
2. Laplace (additive) pseudocount smoothing and log2-odds scoring.
3. Greedy Motif Search and Gibbs Sampling for de novo motif discovery in FASTA files.
4. Backward-compatible Rosalind/Stepik stdin -> stdout execution.
"""

import argparse
import math
import random
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

NUCLEOTIDES = ("A", "C", "G", "T")
COMPLEMENT_TABLE = str.maketrans("ACGTacgt", "TGCAtgca")


@dataclass(frozen=True)
class MotifHit:
    """Represents a scored candidate binding site on double-stranded DNA."""

    kmer: str  # Oriented 5'->3' in the motif's reference direction
    genomic_seq: str  # Exact sequence on the forward (+) strand
    position: int  # 0-based start index on the forward (+) strand
    strand: str  # '+' (forward) or '-' (reverse complement)
    score: float  # Log2-odds score or exact probability


def reverse_complement(seq: str) -> str:
    """Returns the 5'->3' reverse complement of a DNA string."""
    return seq.translate(COMPLEMENT_TABLE)[::-1]


def parse_fasta(filepath: Path) -> Iterator[Tuple[str, str]]:
    """Parses a single- or multi-record FASTA file without external dependencies."""
    header: Optional[str] = None
    chunks: List[str] = []

    with filepath.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks).upper()
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)

        if header is not None:
            yield header, "".join(chunks).upper()


def compute_background_frequencies(
    sequences: List[str], pseudocount: float = 1.0
) -> Dict[str, float]:
    """Estimates pooled empirical background nucleotide frequencies across sequences."""
    counts = {nuc: pseudocount for nuc in NUCLEOTIDES}
    total = pseudocount * len(NUCLEOTIDES)

    for seq in sequences:
        for base in seq:
            if base in counts:
                counts[base] += 1.0
                total += 1.0

    return {nuc: counts[nuc] / total for nuc in NUCLEOTIDES}


def build_profile_from_motifs(
    motifs: List[str], pseudocount: float = 1.0
) -> Dict[str, List[float]]:
    """Constructs a Laplace-smoothed 4 x k Position Probability Matrix from aligned k-mers."""
    if not motifs:
        raise ValueError("Cannot build profile from an empty motif list.")

    k = len(motifs[0])
    num_motifs = len(motifs)
    denom = num_motifs + (4.0 * pseudocount)

    profile: Dict[str, List[float]] = {nuc: [0.0] * k for nuc in NUCLEOTIDES}
    for j in range(k):
        col_counts = {nuc: pseudocount for nuc in NUCLEOTIDES}
        for motif in motifs:
            base = motif[j]
            if base in col_counts:
                col_counts[base] += 1.0
        for nuc in NUCLEOTIDES:
            profile[nuc][j] = col_counts[nuc] / denom

    return profile


def apply_laplace_smoothing(
    profile: Dict[str, List[float]],
    pseudocount: float = 1.0,
    num_observations: Optional[int] = None,
) -> Dict[str, List[float]]:
    """Applies additive Laplace smoothing to an existing 4 x k matrix."""
    if pseudocount < 0:
        raise ValueError("Pseudocount must be non-negative.")

    k = len(profile["A"])
    smoothed: Dict[str, List[float]] = {nuc: [0.0] * k for nuc in NUCLEOTIDES}

    for j in range(k):
        col_sum = 0.0
        for nuc in NUCLEOTIDES:
            val = profile[nuc][j]
            val = (val * num_observations + pseudocount) if num_observations else (val + pseudocount)
            smoothed[nuc][j] = val
            col_sum += val

        for nuc in NUCLEOTIDES:
            smoothed[nuc][j] /= col_sum

    return smoothed


def build_log_odds_pwm(
    profile: Dict[str, List[float]],
    background: Optional[Dict[str, float]] = None,
    pseudocount: float = 1.0,
    num_observations: Optional[int] = None,
) -> Dict[str, List[float]]:
    """Converts a Profile matrix into a log2-odds Position Weight Matrix (PWM)."""
    if background is None:
        background = {nuc: 0.25 for nuc in NUCLEOTIDES}

    smoothed = apply_laplace_smoothing(profile, pseudocount, num_observations)
    k = len(smoothed["A"])
    pwm: Dict[str, List[float]] = {nuc: [0.0] * k for nuc in NUCLEOTIDES}

    for nuc in NUCLEOTIDES:
        bg_prob = background[nuc]
        if bg_prob <= 0:
            raise ValueError(f"Background probability for {nuc} must be > 0.")
        for j in range(k):
            pwm[nuc][j] = math.log2(smoothed[nuc][j] / bg_prob)

    return pwm


def score_kmer_probability(kmer: str, profile: Dict[str, List[float]]) -> float:
    """Computes exact multiplicative probability of a k-mer."""
    prob = 1.0
    for j, nuc in enumerate(kmer):
        if nuc not in profile:
            return 0.0
        prob *= profile[nuc][j]
    return prob


def score_kmer_log_odds(kmer: str, pwm: Dict[str, List[float]]) -> float:
    """Computes additive log2-odds score of a k-mer."""
    score = 0.0
    for j, nuc in enumerate(kmer):
        if nuc not in pwm:
            return float("-inf")
        score += pwm[nuc][j]
    return score


def scan_best_hit(
    text: str,
    k: int,
    profile: Dict[str, List[float]],
    use_log_odds: bool = False,
    pseudocount: float = 0.0,
    background: Optional[Dict[str, float]] = None,
    double_stranded: bool = False,
    num_observations: Optional[int] = None,
) -> MotifHit:
    """Finds the highest-scoring k-mer across forward (and optionally reverse) strands."""
    text = text.upper()
    if k <= 0 or k > len(text):
        raise ValueError(f"Invalid k={k} for sequence of length {len(text)}.")

    if use_log_odds:
        effective_pseudo = pseudocount if pseudocount > 0 else 1e-6
        matrix = build_log_odds_pwm(profile, background, effective_pseudo, num_observations)
        scorer = score_kmer_log_odds
    else:
        matrix = apply_laplace_smoothing(profile, pseudocount, num_observations) if pseudocount > 0 else profile
        scorer = score_kmer_probability

    best_hit = MotifHit(
        kmer=text[:k],
        genomic_seq=text[:k],
        position=0,
        strand="+",
        score=float("-inf"),
    )

    for i in range(len(text) - k + 1):
        fwd_kmer = text[i : i + k]
        if any(base not in NUCLEOTIDES for base in fwd_kmer):
            continue

        # 1. Evaluate forward (+) strand
        fwd_score = scorer(fwd_kmer, matrix)
        if fwd_score > best_hit.score:
            best_hit = MotifHit(
                kmer=fwd_kmer,
                genomic_seq=fwd_kmer,
                position=i,
                strand="+",
                score=fwd_score,
            )

        # 2. Evaluate reverse-complement (-) strand
        if double_stranded:
            rev_kmer = reverse_complement(fwd_kmer)
            rev_score = scorer(rev_kmer, matrix)
            if rev_score > best_hit.score:
                best_hit = MotifHit(
                    kmer=rev_kmer,
                    genomic_seq=fwd_kmer,
                    position=i,
                    strand="-",
                    score=rev_score,
                )

    return best_hit


def profile_most_probable_kmer(
    text: str,
    k: int,
    profile: Dict[str, List[float]],
    use_log_odds: bool = False,
    pseudocount: float = 0.0,
    background: Optional[Dict[str, float]] = None,
    double_stranded: bool = False,
) -> str:
    """Convenience wrapper returning the optimal 5'->3' k-mer string."""
    hit = scan_best_hit(
        text=text,
        k=k,
        profile=profile,
        use_log_odds=use_log_odds,
        pseudocount=pseudocount,
        background=background,
        double_stranded=double_stranded,
    )
    return hit.kmer


def compute_information_content(
    motifs: List[str],
    background: Optional[Dict[str, float]] = None,
    pseudocount: float = 1.0,
) -> float:
    """Computes total Kullback-Leibler divergence (Information Content in bits) of a motif set."""
    if background is None:
        background = {nuc: 0.25 for nuc in NUCLEOTIDES}

    profile = build_profile_from_motifs(motifs, pseudocount=pseudocount)
    k = len(profile["A"])
    total_ic = 0.0

    for j in range(k):
        for nuc in NUCLEOTIDES:
            p = profile[nuc][j]
            if p > 0:
                total_ic += p * math.log2(p / background[nuc])

    return total_ic


def _sample_kmer_from_sequence(
    seq: str,
    k: int,
    profile: Dict[str, List[float]],
    double_stranded: bool,
    rng: random.Random,
) -> MotifHit:
    """Samples a candidate k-mer proportionally to its profile probability (Gibbs step)."""
    candidates: List[MotifHit] = []
    weights: List[float] = []

    for i in range(len(seq) - k + 1):
        fwd = seq[i : i + k]
        if any(base not in NUCLEOTIDES for base in fwd):
            continue

        fwd_prob = score_kmer_probability(fwd, profile)
        candidates.append(MotifHit(fwd, fwd, i, "+", fwd_prob))
        weights.append(fwd_prob)

        if double_stranded:
            rev = reverse_complement(fwd)
            rev_prob = score_kmer_probability(rev, profile)
            candidates.append(MotifHit(rev, fwd, i, "-", rev_prob))
            weights.append(rev_prob)

    if not candidates:
        raise ValueError("Sequence contains no valid canonical A/C/G/T k-mers.")

    total_weight = sum(weights)
    if total_weight <= 0.0:
        return rng.choice(candidates)

    return rng.choices(candidates, weights=weights, k=1)[0]


def greedy_motif_search(
    sequences: List[str],
    k: int,
    pseudocount: float = 1.0,
  double_stranded: bool = True,
background: Optional[Dict[str, float]] = None,
) -> Tuple[List[MotifHit], float]:
"""Discovers a conserved motif across sequences using deterministic Greedy Motif Search."""
if not sequences:
raise ValueError("Sequence list cannot be empty.")
seqs = [s.upper() for s in sequences]
if background is None:
background = compute_background_frequencies(seqs, pseudocount=pseudocount)
best_hits: List[MotifHit] = []
best_ic = float("-inf")
first_seq = seqs[0]
for i in range(len(first_seq) - k + 1):
seed_fwd = first_seq[i : i + k]
if any(base not in NUCLEOTIDES for base in seed_fwd):
continue
orientations = [("+", seed_fwd)]
if double_stranded:
orientations.append(("-", reverse_complement(seed_fwd)))
for strand, seed_kmer in orientations:
current_hits = [
MotifHit(
kmer=seed_kmer,
genomic_seq=seed_fwd,
position=i,
strand=strand,
score=0.0,
)
]
for t in range(1, len(seqs)):
profile = build_profile_from_motifs(
[h.kmer for h in current_hits], pseudocount=pseudocount
)
next_hit = scan_best_hit(
text=seqs[t],
k=k,
profile=profile,
use_log_odds=True,
pseudocount=0.0,  # Profile already smoothed
background=background,
double_stranded=double_stranded,
)
current_hits.append(next_hit)
ic = compute_information_content(
[h.kmer for h in current_hits], background=background, pseudocount=pseudocount
)
if ic > best_ic:
best_ic = ic
best_hits = current_hits
# Re-score final hits against the complete motif profile
final_profile = build_profile_from_motifs([h.kmer for h in best_hits], pseudocount=pseudocount)
scored_hits = [
scan_best_hit(
seqs[idx],
k,
final_profile,
use_log_odds=True,
pseudocount=0.0,
background=background,
double_stranded=double_stranded,
)
for idx in range(len(seqs))
]
return scored_hits, best_ic
def gibbs_sampler(
sequences: List[str],
k: int,
iterations: int = 1000,
restarts: int = 20,
pseudocount: float = 1.0,
double_stranded: bool = True,
background: Optional[Dict[str, float]] = None,
seed: Optional[int] = None,
) -> Tuple[List[MotifHit], float]:
"""Discovers a conserved motif across sequences via stochastic Gibbs Sampling."""
if not sequences:
raise ValueError("Sequence list cannot be empty.")
seqs = [s.upper() for s in sequences]
if background is None:
background = compute_background_frequencies(seqs, pseudocount=pseudocount)
rng = random.Random(seed)
num_seqs = len(seqs)
global_best_hits: List[MotifHit] = []
global_best_ic = float("-inf")
for _ in range(restarts):
# Random initialization across all sequences
current_hits: List[MotifHit] = []
for seq in seqs:
valid_starts = [
i
for i in range(len(seq) - k + 1)
if all(b in NUCLEOTIDES for b in seq[i : i + k])
]
if not valid_starts:
raise ValueError("At least one sequence lacks valid canonical A/C/G/T k-mers.")
pos = rng.choice(valid_starts)
fwd = seq[pos : pos + k]
if double_stranded and rng.choice([True, False]):
current_hits.append(MotifHit(reverse_complement(fwd), fwd, pos, "-", 0.0))
else:
current_hits.append(MotifHit(fwd, fwd, pos, "+", 0.0))
best_run_hits = list(current_hits)
best_run_ic = compute_information_content(
[h.kmer for h in current_hits], background=background, pseudocount=pseudocount
)
for _step in range(iterations):
holdout_idx = rng.randrange(num_seqs)
retained_kmers = [
current_hits[idx].kmer for idx in range(num_seqs) if idx != holdout_idx
]
profile = build_profile_from_motifs(retained_kmers, pseudocount=pseudocount)
sampled_hit = _sample_kmer_from_sequence(
seqs[holdout_idx], k, profile, double_stranded=double_stranded, rng=rng
)
current_hits[holdout_idx] = sampled_hit
current_ic = compute_information_content(
[h.kmer for h in current_hits], background=background, pseudocount=pseudocount
)
if current_ic > best_run_ic:
best_run_ic = current_ic
best_run_hits = list(current_hits)
if best_run_ic > global_best_ic:
global_best_ic = best_run_ic
global_best_hits = best_run_hits
# Compute final log2-odds scores for each hit under the converged profile
final_profile = build_profile_from_motifs(
[h.kmer for h in global_best_hits], pseudocount=pseudocount
)
final_pwm = build_log_odds_pwm(final_profile, background=background, pseudocount=0.0)
final_hits = [
MotifHit(
kmer=h.kmer,
genomic_seq=h.genomic_seq,
position=h.position,
strand=h.strand,
score=score_kmer_log_odds(h.kmer, final_pwm),
)
for h in global_best_hits
]
return final_hits, global_best_ic
def consensus_sequence(motifs: List[str]) -> str:
"""Derives the majority-vote consensus sequence from aligned k-mers."""
k = len(motifs[0])
consensus = []
for j in range(k):
counts = {nuc: 0 for nuc in NUCLEOTIDES}
for m in motifs:
counts[m[j]] += 1
consensus.append(max(NUCLEOTIDES, key=lambda n: counts[n]))
return "".join(consensus)
def parse_matrix_lines(lines: List[str]) -> Dict[str, List[float]]:
"""Parses 4 rows of space-separated floats into a profile dictionary."""
if len(lines) < 4:
raise ValueError("Profile matrix requires 4 rows (A, C, G, T).")
return {
nuc: [float(val) for val in lines[idx].strip().split()]
for idx, nuc in enumerate(NUCLEOTIDES)
}
def main() -> None:
parser = argparse.ArgumentParser(
description="Double-Stranded PWM Scanner & De Novo Motif Discovery Pipeline."
)
parser.add_argument("--fasta", type=Path, help="Input multi-FASTA file.")
parser.add_argument(
"--profile",
type=Path,
help="Optional 4-row profile matrix file. If omitted with --fasta, runs de novo discovery.",
)
parser.add_argument(
"--algorithm",
choices=("gibbs", "greedy"),
default="gibbs",
help="De novo discovery algorithm when --profile is omitted (default: gibbs).",
)
parser.add_argument("-k", type=int, default=12, help="Motif length for de novo discovery.")
parser.add_argument("--iterations", type=int, default=1000, help="Gibbs sampling iterations.")
parser.add_argument("--restarts", type=int, default=20, help="Gibbs sampling random restarts.")
parser.add_argument("--seed", type=int, default=None, help="Random seed for reproducibility.")
parser.add_argument(
"--pseudocount", type=float, default=1.0, help="Laplace pseudocount (default: 1.0)."
)
parser.add_argument(
"--single-stranded",
action="store_true",
help="Scan forward (+) strand only (default scans both + and - strands for FASTA).",
)
parser.add_argument(
"--log-odds",
action="store_true",
help="Use log2-odds PWM scoring.",
)
parser.add_argument(
"--empirical-bg",
action="store_true",
help="Estimate background nucleotide frequencies from the FASTA sequences.",
)
args = parser.parse_args()
# Mode 1: FASTA Input (Known Profile Scan OR De Novo Motif Discovery)
if args.fasta:
records = list(parse_fasta(args.fasta))
if not records:
raise ValueError(f"No FASTA records found in {args.fasta}.")
headers = [r[0] for r in records]
seqs = [r[1] for r in records]
double_stranded = not args.single_stranded
bg = compute_background_frequencies(seqs, args.pseudocount) if args.empirical_bg else None
# Submode 1A: Known Profile Scan
if args.profile:
matrix_lines = [
ln for ln in args.profile.read_text(encoding="utf-8").splitlines() if ln.strip()
]
profile = parse_matrix_lines(matrix_lines)
k = len(profile["A"])
for header, seq in records:
hit = scan_best_hit(
text=seq,
k=k,
profile=profile,
use_log_odds=args.log_odds,
pseudocount=args.pseudocount,
background=bg,
double_stranded=double_stranded,
)
metric = "log2_odds" if args.log_odds else "prob"
print(
f">{header}\tpos={hit.position}\tstrand={hit.strand}\t"
f"motif={hit.kmer}\tgenomic={hit.genomic_seq}\t{metric}={hit.score:.6f}"
)
return
# Submode 1B: De Novo Motif Discovery (Gibbs Sampler or Greedy Search)
if args.algorithm == "gibbs":
hits, total_ic = gibbs_sampler(
sequences=seqs,
k=args.k,
iterations=args.iterations,
restarts=args.restarts,
pseudocount=args.pseudocount,
double_stranded=double_stranded,
background=bg,
seed=args.seed,
)
else:
hits, total_ic = greedy_motif_search(
sequences=seqs,
k=args.k,
pseudocount=args.pseudocount,
double_stranded=double_stranded,
background=bg,
)
cons = consensus_sequence([h.kmer for h in hits])
print(f"# Algorithm: {args.algorithm.upper()} | k={args.k} | Consensus: {cons} | IC: {total_ic:.4f} bits")
for header, hit in zip(headers, hits):
print(
f">{header}\tpos={hit.position}\tstrand={hit.strand}\t"
f"motif={hit.kmer}\tgenomic={hit.genomic_seq}\tlog2_odds={hit.score:.6f}"
)
return
# Mode 2: Standard Rosalind / Stepik stdin -> stdout execution
lines = [line.strip() for line in sys.stdin if line.strip()]
if not lines:
return
text = lines[0]
k = int(lines[1])
profile = parse_matrix_lines(lines[2:6])
print(profile_most_probable_kmer(text, k, profile))
if name == "main":
main()
