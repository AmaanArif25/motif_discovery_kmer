Double-Stranded PWM Scanner & De Novo Motif Discovery Pipeline

A computational genomics toolkit for identifying transcription factor binding sites (TFBS) in double-stranded DNA. Integrates forward and reverse-complement Position Weight Matrix (PWM) scanning, Laplace pseudocount smoothing, and log-odds scoring into two foundational de novo motif discovery algorithms: Gibbs Sampling and Greedy Motif Search.

1. Complete Source Code (profile_kmer.py)

This single-file module has zero external dependencies and uses the Python 3.9+ standard library. It supports both de novo motif discovery across multi-FASTA files and exact Rosalind/Stepik stdin → stdout execution.
2. Research Context & Target Questions

2.1 Biological Background

In eukaryotic and prokaryotic genomes, transcription factors bind double-stranded DNA in either orientation (5' → 3' on the forward + strand or 5' → 3' on the reverse-complement - strand) upstream or downstream of target promoters.

Furthermore, when analyzing unannotated ChIP-seq peaks or co-regulated gene promoters, the binding motif is often unknown a priori and must be inferred de novo across multiple sequences simultaneously.

2.2 Target Research Questions

Known-Motif Localization: Given an empirically derived Position Frequency Matrix, how do we accurately localize candidate binding sites across both DNA strands of FASTA sequences while preventing finite-sample zero-frequency collapse and floating-point underflow?

De Novo Motif Inference: Given a set of $t$ unaligned genomic sequences (e.g., ChIP-seq peaks), how can we jointly infer the latent $k$-mer binding sites, strand orientations, and consensus Position Weight Matrix that maximize Information Content (Kullback-Leibler divergence)?

3. Algorithmic Architecture

3.1 Double-Stranded Log-Odds Scanning

For every window $i$ in the forward DNA sequence:

$$
i \in [0,n-k]
$$

the scanner evaluates both the forward $k$-mer and its reverse complement against a Laplace-smoothed $\log_2$-odds Position Weight Matrix (PWM).

The scoring equation is:

$$
\text{Score}(s) =
\sum_{j=0}^{k-1}
\log_2
\left(
\frac{P'_{s_j,j}}{B(s_j)}
\right)
$$

where:

$P'_{b,j}$ is the smoothed probability of nucleotide $b$ at position $j$.

$B(b)$ is the empirical or uniform background nucleotide frequency.

$s_j$ is the nucleotide at position $j$ in the candidate motif.

$k$ is the motif length.

3.2 De Novo Discovery Engines

Gibbs Sampler (--algorithm gibbs)

Iteratively holds out one sequence $S_{i^}$, constructs a smoothed profile from the remaining $t-1$ sequences, and stochastically samples a new binding site and strand orientation in $S_{i^}$ proportional to:

$$
P(s \mid \text{Profile})
$$

Uses multiple random restarts to escape local optima.

Greedy Motif Search (--algorithm greedy)

Deterministically seeds candidate motifs from every forward and reverse-complement $k$-mer in the first sequence and iteratively recruits the highest-scoring site in each subsequent sequence.

Objective Function: Information Content

Both algorithms select the motif alignment maximizing relative entropy (in bits), calculated using Kullback-Leibler divergence:

$$
\text{IC} =
\sum_{j=0}^{k-1}
\sum_{b \in {A,C,G,T}}
P'{b,j}
\log_2
\left(
\frac{P'{b,j}}{B(b)}
\right)
$$

where:

$P'_{b,j}$ represents the nucleotide probability at position $j$.

$B(b)$ represents the background nucleotide probability.

$k$ represents the motif length.

4. Command-Line Usage

A. De Novo Motif Discovery on Multi-FASTA Files

Run Gibbs Sampling across both DNA strands (+ and -) to discover a 12-bp motif.

python3 profile_kmer.py \
  --fasta chip_seq_peaks.fasta \
  --algorithm gibbs \
  -k 12 \
  --restarts 25 \
  --iterations 1500 \
  --empirical-bg \
  --seed 42

Sample Output

# Algorithm: GIBBS | k=12 | Consensus: ACGGGGATTACC | IC: 16.8421 bits
>peak_1    pos=42    strand=+    motif=ACGGGGATTACC    genomic=ACGGGGATTACC    log2_odds=14.102340
>peak_2    pos=19    strand=-    motif=ACGGGGATTACT    genomic=AGTAATCCCCGT    log2_odds=12.489112
>peak_3    pos=87    strand=+    motif=ACGGGGATTACC    genomic=ACGGGGATTACC    log2_odds=14.102340

Note: When strand=-, genomic shows the actual sequence on the forward (+) strand, while motif shows its reverse-complement orientation aligned to the PWM.

B. Known Profile Scanning on FASTA Sequences

Scan a FASTA file using an existing four-row profile matrix (motif.pfm).

python3 profile_kmer.py \
  --fasta promoters.fasta \
  --profile motif.pfm \
  --log-odds \
  --pseudocount 1.0 \
  --empirical-bg

C. Standard Benchmark Mode (stdin → stdout)

Preserves exact single-stranded probability calculation for Rosalind/Stepik problems.

python3 profile_kmer.py < input.txt


Running the Tests

python3 -m unittest test_profile_kmer.py -v

7. References & Citations

Lawrence, C. E., Altschul, S. F., Boguski, M. S., Liu, J. S., Neuwald, A. F., & Wootton, J. C. (1993). Detecting subtle sequence signals: a Gibbs sampling strategy for multiple alignment. Science, 262(5131), 208–214. https://doi.org/10.1126/science.8211139

Compeau, P., & Pevzner, P. A. (2018). Bioinformatics Algorithms: An Active Learning Approach (3rd ed., Vol. 1, Chapter 2). Active Learning Publishers. ISBN: 978-0990374633.

Stormo, G. D. (2000). DNA binding sites: representation and discovery. Bioinformatics, 16(1), 16–23. https://doi.org/10.1093/bioinformatics/16.1.16

Wasserman, W. W., & Sandelin, A. (2004). Applied bioinformatics for the identification of regulatory elements. Nature Reviews Genetics, 5(4), 276–287. https://doi.org/10.1038/nrg1315
