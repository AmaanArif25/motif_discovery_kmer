# Double-Stranded PWM Scanner & *De Novo* Motif Discovery Pipeline

A Python-based computational genomics toolkit for identifying transcription factor binding sites (TFBS) in double-stranded DNA sequences. The implementation integrates **Position Weight Matrix (PWM) scanning, reverse-complement sequence analysis, Laplace pseudocount smoothing, log2-odds scoring, Greedy Motif Search, and Gibbs Sampling** for both known-motif localization and *de novo* regulatory motif discovery.

The pipeline supports multi-FASTA input, empirical nucleotide background estimation, information content analysis, and standard Rosalind/Stepik stdin-to-stdout execution.

---

## 1. Research Context & Biological Motivation

### 1.1 Biological Background

Transcription factors regulate gene expression by recognizing short, partially conserved DNA sequences known as transcription factor binding sites (TFBS). These regulatory motifs are generally located within promoter regions, enhancers, and other regulatory genomic elements.

A binding motif is rarely represented by an identical nucleotide sequence across all genomic locations. Instead, biological binding sites exhibit positional nucleotide variability, allowing transcription factors to recognize multiple related sequences.

Furthermore, transcription factors can bind DNA in either orientation:

- **Forward (+) strand:** The motif is identified directly on the reference DNA strand.
- **Reverse (-) strand:** The motif is identified using the reverse complement of the reference DNA sequence.

Consequently, computational motif identification requires probabilistic sequence representations capable of capturing nucleotide variation while accounting for both DNA strands.

### 1.2 Research Questions

This implementation addresses two fundamental computational genomics problems:

1. **Known-Motif Localization:** Given an experimentally derived Position Frequency Matrix or Position Probability Matrix, how can candidate transcription factor binding sites be identified across both DNA strands while minimizing zero-frequency problems and numerical underflow?

2. **De Novo Motif Discovery:** Given a collection of unaligned genomic DNA sequences, how can conserved regulatory motifs, their strand orientations, and their corresponding position-specific probability distributions be computationally inferred?

---

## 2. Mathematical Formulation

### 2.1 Position Probability Matrix (PPM)

Let the DNA alphabet be:

$$
\Sigma = \{A,C,G,T\}
$$

For a motif of length \(k\), a Position Probability Matrix (PPM) is represented as a \(4 \times k\) matrix.

Each element represents the probability of observing nucleotide \(b\) at motif position \(j\):

$$
P_{b,j} =
\frac{N_{b,j}}{t}
$$

where:

- \(P_{b,j}\) is the probability of nucleotide \(b\) at position \(j\).
- \(N_{b,j}\) is the observed frequency of nucleotide \(b\) at position \(j\).
- \(t\) is the number of aligned motif sequences.
- \(b \in \{A,C,G,T\}\).
- \(j \in \{0,1,\ldots,k-1\}\).

For every motif position, the nucleotide probabilities satisfy:

$$
\sum_{b \in \Sigma} P_{b,j} = 1
$$

### 2.2 Laplace Pseudocount Smoothing

A major limitation of empirical nucleotide frequencies is the occurrence of zero probabilities when a nucleotide is absent from a particular motif position.

To prevent zero-probability collapse, the implementation applies additive Laplace smoothing.

The smoothed probability is:

$$
P'_{b,j} =
\frac{N_{b,j}+\alpha}
{t+4\alpha}
$$

where:

- \(\alpha\) represents the pseudocount.
- \(N_{b,j}\) represents the observed nucleotide count.
- \(t\) represents the number of aligned sequences.
- Four represents the number of possible DNA nucleotides.

The default pseudocount is:

$$
\alpha = 1
$$

This approach ensures that every nucleotide receives a nonzero probability when a positive pseudocount is used.

### 2.3 Profile-Based Probability Scoring

Assuming positional independence across a binding motif, the probability of generating a candidate \(k\)-mer \(s\) from a profile matrix \(P\) is calculated as:

$$
\Pr(s \mid P) =
\prod_{j=0}^{k-1} P_{s_j,j}
$$

where \(s_j\) represents the nucleotide at position \(j\).

For a DNA sequence \(Text\) of length \(N\), the scanner evaluates every possible sliding window:

$$
s_i = Text[i:i+k]
$$

The profile-most probable \(k\)-mer is:

$$
s^* =
\underset{0 \leq i \leq N-k}{\arg\max}
\Pr(s_i \mid P)
$$

This provides the foundation for identifying the most probable motif within a genomic region.

### 2.4 Position Weight Matrix and Log2-Odds Scoring

For improved numerical stability and biological interpretation, the implementation converts the smoothed probability matrix into a Position Weight Matrix (PWM).

The log2-odds weight for nucleotide \(b\) at position \(j\) is:

$$
W_{b,j} =
\log_2
\left(
\frac{P'_{b,j}}{B(b)}
\right)
$$

where:

- \(P'_{b,j}\) is the smoothed nucleotide probability.
- \(B(b)\) is the background probability of nucleotide \(b\).

The background distribution can be uniform:

$$
B(A)=B(C)=B(G)=B(T)=0.25
$$

Alternatively, empirical background frequencies can be estimated from the input FASTA sequences.

The log2-odds score of a candidate \(k\)-mer is:

$$
Score(s) =
\sum_{j=0}^{k-1}
\log_2
\left(
\frac{P'_{s_j,j}}{B(s_j)}
\right)
$$

A higher score indicates that the candidate sequence is more strongly represented by the motif profile relative to the assumed background nucleotide distribution.

### 2.5 Reverse-Complement Strand Analysis

For a DNA sequence \(S\), the reverse complement is calculated by reversing the nucleotide sequence and replacing each nucleotide with its complementary base:

$$
A \leftrightarrow T
$$

$$
C \leftrightarrow G
$$

Mathematically:

$$
RC(S)=Complement(Reverse(S))
$$

For every genomic sliding window, the pipeline evaluates:

1. The original forward-strand \(k\)-mer.
2. Its reverse-complement representation.

Both candidates are scored against the same motif profile, allowing the algorithm to identify binding sites independently of their genomic orientation.

### 2.6 Information Content and Motif Conservation

The implementation evaluates motif conservation using Kullback-Leibler divergence relative to the background nucleotide distribution.

The information content (IC) of an aligned motif collection is calculated as:

$$
IC =
\sum_{j=0}^{k-1}
\sum_{b \in \Sigma}
P'_{b,j}
\log_2
\left(
\frac{P'_{b,j}}{B(b)}
\right)
$$

The resulting value is expressed in bits.

Higher information content indicates that the motif positions exhibit greater nucleotide conservation relative to the background distribution.

Both Greedy Motif Search and Gibbs Sampling use this measure to evaluate candidate motif alignments.

---

## 3. Algorithmic Architecture

### 3.1 Double-Stranded PWM Scanning

The PWM scanner performs systematic sliding-window evaluation across genomic DNA sequences.

For each valid window:

1. Extract the forward-strand \(k\)-mer.
2. Evaluate its probability or log2-odds score.
3. Generate its reverse complement when double-stranded scanning is enabled.
4. Evaluate the reverse-complement candidate.
5. Retain the highest-scoring candidate.

Each identified motif is represented using the `MotifHit` data structure, which records:

- `kmer`: Motif sequence oriented in the reference motif direction.
- `genomic_seq`: Original sequence on the forward genomic strand.
- `position`: Zero-based genomic start position.
- `strand`: Identified orientation (`+` or `-`).
- `score`: Probability or log2-odds score.

### 3.2 Greedy Motif Search

The Greedy Motif Search algorithm performs deterministic motif discovery across multiple DNA sequences.

Its computational workflow is:

1. Extract candidate \(k\)-mers from the first DNA sequence.
2. Generate forward and reverse-complement seed orientations.
3. Construct a probability profile using the current motif collection.
4. Scan the next DNA sequence to identify its highest-scoring candidate.
5. Iteratively expand the motif collection across all remaining sequences.
6. Calculate the information content of the resulting alignment.
7. Retain the candidate alignment with the highest information content.

This approach provides a deterministic strategy for identifying conserved motifs across multiple genomic sequences.

### 3.3 Gibbs Sampling

Gibbs Sampling provides a stochastic approach to *de novo* motif discovery.

Instead of deterministically selecting every motif, the algorithm iteratively updates candidate binding sites using probability-weighted sampling.

The workflow consists of:

1. Randomly initialize one candidate \(k\)-mer in each DNA sequence.
2. Select one sequence to temporarily exclude from the motif collection.
3. Construct a smoothed profile using the remaining \(t-1\) sequences.
4. Calculate the probability of every valid candidate \(k\)-mer in the excluded sequence.
5. Sample a new candidate proportionally to its profile probability.
6. Replace the previously selected motif.
7. Calculate the information content of the updated alignment.
8. Retain the best alignment observed during the sampling process.

Multiple independent random restarts are supported to improve the exploration of alternative motif configurations.

A random seed can also be supplied to make the stochastic procedure reproducible.

### 3.4 Background Frequency Estimation

The pipeline supports pooled empirical background nucleotide estimation.

For nucleotide \(b\), the background probability is:

$$
B(b) =
\frac{C_b+\alpha}
{\sum_{x \in \Sigma}C_x+4\alpha}
$$

where \(C_b\) is the total observed count of nucleotide \(b\) across the input sequences.

This allows motif scoring to account for nucleotide composition differences between genomic datasets.

---

## 5. Command-Line Usage

### 5.1 De Novo Motif Discovery Using Gibbs Sampling

Identify a conserved 12-bp motif across multiple ChIP-seq peak sequences using both DNA strands.

```bash
python3 profile_kmer.py \
  --fasta chip_seq_peaks.fasta \
  --algorithm gibbs \
  -k 12 \
  --restarts 25 \
  --iterations 1500 \
  --empirical-bg \
  --seed 42
```

**Parameters:**

- `--fasta`: Input multi-FASTA file.
- `--algorithm gibbs`: Selects Gibbs Sampling.
- `-k 12`: Specifies motif length.
- `--restarts 25`: Number of independent sampling restarts.
- `--iterations 1500`: Number of iterations per restart.
- `--empirical-bg`: Estimates background nucleotide frequencies.
- `--seed 42`: Sets the random seed for reproducibility.

**Illustrative Output:**

```text
# Algorithm: GIBBS | k=12 | Consensus: ACGGGGATTACC | IC: 16.8421 bits
>peak_1 pos=42 strand=+ motif=ACGGGGATTACC genomic=ACGGGGATTACC log2_odds=14.102340
>peak_2 pos=19 strand=- motif=ACGGGGATTACT genomic=AGTAATCCCCGT log2_odds=12.489112
>peak_3 pos=87 strand=+ motif=ACGGGGATTACC genomic=ACGGGGATTACC log2_odds=14.102340
```

*Note: When `strand=-`, `motif` represents the reverse-complement sequence oriented in the motif reference direction, whereas `genomic` retains the original sequence on the forward genomic strand.*

### 5.2 De Novo Motif Discovery Using Greedy Search

Run deterministic motif discovery across multiple FASTA sequences:

```bash
python3 profile_kmer.py \
  --fasta chip_seq_peaks.fasta \
  --algorithm greedy \
  -k 12 \
  --empirical-bg
```

The output includes the identified motif sequences, genomic positions, strand orientations, consensus sequence, and total information content.

### 5.3 Known-Profile Scanning

Scan genomic sequences using an existing four-row profile matrix.

```bash
python3 profile_kmer.py \
  --fasta promoters.fasta \
  --profile motif.pfm \
  --log-odds \
  --pseudocount 1.0 \
  --empirical-bg
```

The profile file must contain four rows of space-separated nucleotide probabilities in the following order:

1. A
2. C
3. G
4. T

The pipeline identifies the highest-scoring motif in each FASTA record.

### 5.4 Standard Rosalind / Stepik Benchmark Mode

The implementation preserves the standard stdin-to-stdout execution mode for profile-most probable \(k\)-mer problems.

```bash
python3 profile_kmer.py < input.txt
```

The input contains:

- First line: DNA sequence.
- Second line: Motif length \(k\).
- Next four lines: Profile probability matrix (A, C, G, T).

The output is a single profile-most probable \(k\)-mer.

This mode retains the original probability-based scoring approach without automatically enabling double-stranded scanning or log-odds scoring.

---

## 7. Computational Complexity

Let:

- \(N\) = Length of an individual DNA sequence.
- \(k\) = Motif length.
- \(t\) = Number of DNA sequences.
- \(R\) = Number of Gibbs sampling restarts.
- \(I\) = Number of Gibbs sampling iterations.

### 7.1 PWM Scanning

The scanner evaluates \(N-k+1\) possible windows, with each candidate requiring \(O(k)\) operations.

Therefore:

$$
T(N,k)=O((N-k+1)k)
$$

Simplifying:

$$
T(N,k)=O(Nk)
$$

When both DNA strands are evaluated, the asymptotic complexity remains unchanged:

$$
T_{\text{double}}(N,k)=O(Nk)
$$

### 7.2 Greedy Motif Search

For \(t\) sequences of approximately length \(N\), each seed candidate is progressively evaluated against the remaining sequences.

The approximate time complexity is:

$$
T_{\text{greedy}} =
O(t^2Nk)
$$

This represents the dominant profile construction and scanning operations, assuming all sequences have comparable lengths.

### 7.3 Gibbs Sampling

For every iteration, the algorithm constructs a profile from the retained motifs and samples a new candidate from the selected sequence.

The approximate time complexity is:

$$
T_{\text{Gibbs}} =
O(RItk)
$$

This assumes approximately \(N\) valid candidate windows per sequence and fixed motif length \(k\).

### 7.4 Space Complexity

The primary data structures include:

- Profile and PWM matrices: \(O(k)\).
- Candidate motif collections: \(O(tk)\).
- Sequence storage: \(O(tN)\).
- Candidate windows during Gibbs sampling: \(O(N)\).

The overall space requirement is:

$$
S = O(tN+tk+N)
$$

excluding additional runtime and input-output overhead.

---

## 8. Input Requirements and Supported Formats

**Supported input formats:**

- Single-record FASTA.
- Multi-record FASTA.
- Four-row nucleotide probability matrices.
- Standard Rosalind/Stepik text input.

**Supported nucleotide alphabet:**

$$
\Sigma = \{A,C,G,T\}
$$

Sequences are converted to uppercase before processing. Windows containing ambiguous or noncanonical nucleotide characters are excluded from motif scanning and sampling.

**Software requirements:**

- Python 3.9 or later.
- Python standard library.
- No external third-party dependencies.

---

## 9. References

1. Lawrence, C. E., Altschul, S. F., Boguski, M. S., Liu, J. S., Neuwald, A. F., & Wootton, J. C. (1993). Detecting subtle sequence signals: a Gibbs sampling strategy for multiple alignment. *Science*, 262(5131), 208–214. https://doi.org/10.1126/science.8211139

2. Compeau, P., & Pevzner, P. A. (2018). *Bioinformatics Algorithms: An Active Learning Approach* (3rd ed., Vol. 1). Active Learning Publishers.

3. Stormo, G. D. (2000). DNA binding sites: representation and discovery. *Bioinformatics*, 16(1), 16–23. https://doi.org/10.1093/bioinformatics/16.1.16

4. Wasserman, W. W., & Sandelin, A. (2004). Applied bioinformatics for the identification of regulatory elements. *Nature Reviews Genetics*, 5(4), 276–287. https://doi.org/10.1038/nrg1315

---
The stochastic Gibbs Sampling procedure supports explicit random seed configuration to facilitate reproducibility across computational experiments.

For reproducible analyses, document the motif length, pseudocount, background nucleotide distribution,
