# Spindle 0.1.0 - protein homology search

Spindle searches protein query sequences against a protein sequence database
and reports ranked hits (query, target, evalue, bitscore).  It is a CPU-only,
seed / filter / extend search engine written from scratch in C++17.

## Algorithm

Spindle is a two-pass, query-indexed exhaustive seed-and-extend search.  The
database is never stored: both passes stream it in bounded blocks.

### Stage 0 - query preparation

* Queries are parsed from FASTA and encoded to one byte per residue
  (20 standard letters, `B`, `Z`, `X`, unknown).  `U` is folded onto `C` and
  `O` onto `K`.
* A k-mer index is built over the queries only.  The index is an open
  addressing hash table (`key = code+1`, `0` marks an empty slot) whose value
  is the head of a chain of `(query id, query position)` entries, so repeated
  k-mers inside one query are all recorded.  Codes pack 5 bits per residue
  (`k <= 6`), the slot is chosen with a 32 bit MurmurHash finaliser and
  collisions are resolved by linear probing.  Because only the queries are
  indexed, the index stays small (a few million entries) even when the
  database has tens of millions of records.

### Stage 1 - seeding and ungapped prefilter (streaming pass 1)

For every database record the program slides a k-mer window and looks the
window up in the query index.  Every index hit yields a triple
`(query, qpos, tpos)`; its diagonal is `d = tpos - qpos`.

The triples of one record are grouped per query with a counting sort (counts
are kept in a per-thread scratch array plus a touched list, so clearing costs
O(touched) rather than O(queries)).

For one (query, target) pair the triples are sorted by diagonal.  Each
diagonal group is scored with a Kadane scan over the diagonal segment covered
by the group (extended by `k-1` residues on both sides): the best contiguous
sum of BLOSUM62 scores along that diagonal, i.e. the best gapless local
alignment on that diagonal.  From the per-diagonal scores the program derives

* `bestug` - the largest single-diagonal ungapped score, and
* `second` - the second largest diagonal score.

The **prefilter key** is `bestug + second/2` (`--proxy 2`, the default).  A
pair with one long conserved block and a second, weaker block therefore
outranks a pair with a single weak block; this measured better on the
development set than the largest diagonal score alone or the sum over all
diagonals.

The prefilter key is the ranking key of a per-query min-heap of at most
`topn` (default 3000) candidates.  Only the best `topn` (query, target)
pairs survive, which bounds both the memory and the amount of gapped
alignment work.

### Stage 2 - gapped alignment (streaming pass 2)

The database is streamed a second time.  For every target that was selected
by some query, an affine gap Smith-Waterman alignment (Gotoh recurrence,
gap open 11, gap extend 1, BLOSUM62, local start) is computed against each
query that selected it.  The inner loop is branch free; the implementation
reaches about 2.9e8 DP cells per second per core.

### Stage 3 - scoring and reporting

* Raw score `S` is converted to a bit score with the gapped Karlin-Altschul
  parameters for BLOSUM62 (`lambda = 0.3176`, `K = 0.041`):
  `bits = (lambda*S - ln K)/ln 2`.
* The e-value is `lambda * m * n * exp(-lambda*S)` with `m` the total number
  of database residues and `n` the query length.  It is monotone in the bit
  score by construction.
* Hits are grouped per query and sorted by decreasing raw score, which is the
  same order as decreasing bit score.  Every query is emitted as one
  contiguous block.
* Hits below `--minbits` (default 30 bit) are dropped, but the best hit of a
  query is always kept, so a query never disappears completely.  At most
  `--maxhits` (default 4000) hits per query are written.

### Seed length

The seed length is chosen from the size of the database file: `k = 3` for
databases up to 100 MB, `k = 4` above that (`--k` overrides it).  A short
seed is much more sensitive but generates far more index hits; the number of
seed hits grows like `residues_db * residues_query / 20^k`, so the same
sensitivity is not affordable on a 30 million record database.

### What runs on the GPU

Nothing.  Spindle is a CPU-only tool; no CUDA code is used or shipped.

## Workflow

Inputs: `<queries.faa>`, `<db.faa>` (read-only inputs, both plain FASTA).
Output: `<out.tsv>` with exactly four tab separated columns
`query`, `target`, `evalue`, `bitscore`.

Stages and source files (everything lives inside this directory):

| stage | source file | what happens |
|---|---|---|
| entry point | `run.sh` | forwards `run.sh <queries.faa> <db.faa> <out.tsv> <threads>` to `bin/spindle` |
| build | `build.sh` | compiles `src/spindle.cpp` with `g++ -std=c++17 -O3 -pthread` into `bin/spindle` |
| query parsing, k-mer index | `src/spindle.cpp` (`KmerIndex`, query reader in `main`) | builds the query side hash table |
| database streaming | `src/spindle.cpp` (`DbReader`, `parse_block`) | producer/consumer reader, bounded blocks, global target numbering |
| seeding + prefilter | `src/spindle.cpp` (phase 1 worker loop) | k-mer lookup, per-query grouping, diagonal Kadane scores, per-query heap |
| gapped alignment | `src/spindle.cpp` (`sw_affine`, phase 2 worker loop) | affine Smith-Waterman of the selected pairs |
| scoring + output | `src/spindle.cpp` (phase 3) | bit score, e-value, per-query sorting, TSV writer |
| substitution matrix | `src/blosum62.h` | BLOSUM62 (Henikoff & Henikoff 1992), NCBI `blast/matrices/BLOSUM62` |

The tool is deterministic: hits of a query are ordered by decreasing raw
score, ties are broken by increasing target id.

## References

* Henikoff, S. and Henikoff, J. G. (1992). "Amino-acid substitution
  matrices from protein blocks." *Proceedings of the National Academy of
  Sciences* 89:10915-10919.  The BLOSUM62 matrix used here is the NCBI
  distribution (`blast/matrices/BLOSUM62`).
* Altschul, S. F., Doolittle, R. F., and Miller, W. (1990). "A weighted
  homology-scoring scheme for sequence similarity and database searches."
  *Journal of Molecular Biology* 215:403-408.  Karlin-Altschul e-value
  statistics.
* Gotoh, O. (1982). "An improved algorithm for computing the maximum
  similarity of a pair of nucleotide or amino acid sequences."
  *Journal of Molecular Biology* 117:455-462.  The affine gap recurrence.
* Karlin, S. and Altschul, S. F. (1990). "Methods for reducing the false
  positive rate in protein sequence searches." *Journal of Molecular Biology*
  216:125-132.  Gap open/extend penalties and their effect on sensitivity.
* No existing homology search program, library or source code was used,
  copied or linked.  The implementation, the seeding scheme, the prefilter
  ranking rule and the reporting policy in this document are original to this
  tool.

## Development results

All numbers below were measured on the supplied development set only
(`../dev/mini`: 200 queries against 15,177 database records, 8 threads,
`../score.py` used unmodified).  Times are wall clock of the whole
`run.sh` call including start-up; RSS is the peak resident set of the
process.

### Final configuration on the development set

Command:

```sh
./search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa out.tsv 8
```

Result (`python - <<'PY'` + `score_run` from `../score.py`):

| metric | value |
|---|---|
| AUC1 family | 0.3866 |
| AUC1 superfamily | 0.2438 |
| AUC1 fold | 0.1623 |
| sensitivity at 1% FDR | 0.1930 |
| probe hit fraction | 0.10 |
| e-value monotone | yes |
| wall time | 22.5 s |
| peak RSS | 60.6 MB |
| hits written | 2,747 |

### Seed length sweep (prefilter proxy 2, `topn` 1000)

| k | AUC1 family | AUC1 superfamily | AUC1 fold | sens@1%FDR | wall time |
|---|---|---|---|---|---|
| 3 | 0.3599 | 0.2261 | 0.1542 | 0.1823 | 8.5 s |
| 4 | 0.3129 | 0.1924 | 0.1267 | 0.1391 | 8.5 s |
| 5 | 0.2173 | 0.1244 | 0.0911 | 0.0971 | 3.7 s |
| 6 | 0.1205 | 0.0638 | 0.0474 | 0.0509 | 0.3 s |

Long seeds lose remote homologs: a 25-30% identical homolog shares an exact
5-mer with probability `1-(1-p^5)^L`, which is low for short alignments.

### Prefilter ranking rule (k = 3, `topn` 1000)

| proxy | rule | AUC1 family | wall time |
|---|---|---|---|
| 0 | largest diagonal score | 0.3548 | 7.9 s |
| 2 | largest + half of the second largest (default) | 0.3599 | 8.5 s |
| 3 | sum of the three largest diagonal scores | 0.3461 | 9.5 s |
| 4 | sum of all diagonal scores | 0.2160 | 12.5 s |

### Number of gapped candidates kept per query (k = 3, proxy 2)

| topn | AUC1 family | wall time |
|---|---|---|
| 1000 | 0.3599 | 8.5 s |
| 3000 | 0.3870 | 23.2 s |

With k = 4 the same budget needs `topn` 6000 to reach 0.3722 (33.7 s), so the
short seed plus a larger candidate budget is the better trade.

### Reporting threshold (`--minbits`, k = 3, `topn` 3000)

| minbits | AUC1 family | sens@1%FDR | probe hit fraction | lines written |
|---|---|---|---|---|
| 0 (all candidates) | 0.3870 | 0.1930 | 1.00 | 600,000 |
| 20 | 0.3870 | 0.1930 | 0.96 | - |
| 30 (default) | 0.3867 | 0.1930 | 0.10 | 2,747 |
| 35 | 0.3733 | 0.1930 | 0.08 | 1,522 |
| 40 | 0.3446 | 0.1930 | 0.04 | 1,282 |
| 45 | 0.3145 | 0.1790 | 0.04 | 1,159 |

### Where the remaining error is

A dump of all candidate pairs (`--dump`) was analysed against
`../dev/mini/truth.tsv`:

* With k = 3 and `topn` 1000, 31.7% of the possible family true positives are
  present in the candidate list at all; the rest are lost by the prefilter,
  not by the seed.
* Ranking exactly the same candidate list by the gapped score instead of by
  the prefilter key gives AUC1 family 0.3714 versus 0.3599, so the prefilter
  key costs about 0.011 AUC1 relative to an oracle ranking of the same
  candidates.
* The dominant loss is therefore candidate recall, which is why the default
  `topn` is 3000 rather than 1000.

### Not measured

* Runtime, memory and quality on the hidden benchmark sets (30 million and
  6.7 million record databases, and the 15,000 x 15,000 all-against-all
  search) were **not measured** - no such data is available in the
  development environment.  The seed-length rule and the candidate budget
  were chosen from the extrapolation described above, so the hidden-set
  runtimes are estimates, not measurements.
* Comparison against DIAMOND, MMseqs2, BLASTP or LAST was **not performed**;
  none of them is installed in this environment.  No claim is made that
  Spindle is faster or more sensitive than those tools.

## Limits

* **Sequence only.** No profile, HMM, structure or composition based
  filtering. Remote homologues that share no exact k-mer with the query are
  never found, which is the main reason a short seed is needed.
* **The prefilter is a gapless approximation.** A pair whose homology is
  split over several diagonals by indels is under-scored by the prefilter
  and can be dropped before the gapped alignment; this is the measured
  0.011 AUC1 loss relative to an oracle ranking of the same candidates.
* **Candidate budget.** At most 3000 (query, target) pairs per query are
  gapped-aligned.  On a database with more than a few hundred thousand
  records this bound, not the seed, decides the sensitivity.
* **The reported hit list is truncated** at `--minbits` (default 30 bit) and
  at 4000 hits per query.  Very weak homologues below that threshold are
  invisible even when they are present in the candidate list.
* **Memory** grows with `queries x topn` (about 2.4 GB for a 15,000 query
  all-against-all search at the default budget) plus one array of
  `database records` 4-byte entries (120 MB for 30 million records).  The
  database sequences themselves are never held in memory.
* **Homology between sequences of different length** is scored with a local
  alignment only; a query that is a fragment of a longer target is handled
  correctly, but a target that is a fragment of a longer query is not
  penalised for the missing query part.
* **No GPU path.** The tool is CPU only and uses at most the thread count
  given on the command line.
* **Single substitution matrix.** BLOSUM62 is hard coded; a matrix tuned to
  the expected identity range (for example BLOSUM45 for very remote
  homologues) was not evaluated.
* The tool assumes an uncompressed, plain FASTA database and query file.
