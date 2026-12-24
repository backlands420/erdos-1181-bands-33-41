# Erdős #1181 — exact maxima of q(n, ⌊log n⌋) on the bands e^k ≤ n < e^(k+1), 33 ≤ k ≤ 41

q(n,k) is the least prime that divides none of n+1, …, n+k. Erdős #1181 asks whether
q(n, ⌊log n⌋) < (1−c)(log n)² for some c > 0 and all large n. This repository is a
**finite computation**; it does not decide the asymptotic question.

Previously published: the exact maximum of q(n,⌊log n⌋) on every band e^k ≤ n < e^(k+1)
for k ≤ 20 (erdosproblemaday.com working report on #1181) and for 20 ≤ k ≤ 32
(Bitmatico, Zenodo 10.5281/zenodo.25579850, verified 24 Dec 2026). We extend the table to
**33 ≤ k ≤ 41**, i.e. to every n < e^42 ≈ 1.74·10^18, with the complete list of maximisers.

| k | band [L_k, U_k] | max q | # maximisers | maximisers |
|---|---|---|---|---|
| 33 | 214643579785917 – 583461742527454 | 181 | 3 | 536336285968891, 578503151804943, 578503151804944 |
| 34 | 583461742527455 – 1586013452313430 | 191 | 5 | 606272628502477, 941494569208386, 941494569208387, 941494569208388, 1565898789883459 |
| 35 | 1586013452313431 – 4311231547115195 | 197 | 5 | 2265846429724141, 4108375050336185, 4108375050336186, 4108375050336187, 4108375050336188 |
| 36 | 4311231547115196 – 11719142372802611 | 199 | 1 | 10942434077078393 |
| 37 | 11719142372802612 – 31855931757113756 | 211 | 7 | 15005437276471539, 15005437276471540, 15953732387242534, 25339304455903766, 25339304455903767, 27315349977487691, 28712397168864748 |
| 38 | 31855931757113757 – 86593400423993746 | 227 | 1 | 62674725776354114 |
| 39 | 86593400423993747 – 235385266837019985 | 227 | 6 | 108849078358691439, 112137034665819281, 112137034665819282, 112137034665819283, 119278151636122438, 120942828447098446 |
| 40 | 235385266837019986 – 639843493530054949 | 233 | 8 | 494158158614013081 … 494158158614013088 (eight consecutive n) |
| 41 | 639843493530054950 – 1739274941520501047 | 239 | 3 | 1466090677542220211, 1683449564051151658, 1683449564051151659 |

Consequence: since ⌊log n⌋ = k and log n ≥ k on band k, q(n,⌊log n⌋) ≤ max q_k ≤ 0.1663·k² ≤ 0.1663·(log n)²
for e^33 ≤ n < e^42 (the largest ratio max q_k / k² in these bands is 181/33² = 0.16621, at k = 33). Together with the earlier tables, q(n,⌊log n⌋) < 0.283(log n)²
for every 3 ≤ n < e^42 with ⌊log n⌋ ≥ 20. The ratio max q / k² tends to fall, though not at every step (0.283 at k=20, 0.187 at
k=32, 0.142 at k=41; corrected 24 Dec 2026, as pointed out by the Erdős Problem a Day review), consistent with Tao's heuristic q ≍ log n·log log n / log log log n.

Machine-readable table: `table_k20_41.txt` (k L U maxq count maximisers…). Rows 20–32 are our own
recomputation and agree exactly with the published tables.

## Method (complete search)

* Primes p ≤ k divide every block of k consecutive integers. For p > k:
  p | (n+1)…(n+k) ⇔ n mod p ∈ {p−k, …, p−1}. So q(n,k) ≥ T ⇔ this holds for every prime k < p < T.
* For each band we take T = 5k and list **every** n in the band with q(n,k) ≥ T. Choose the s largest
  primes in (k,T) (s = 8–11) with product M > U_k; the admissible residues mod M are sums a + b (+x) of
  CRT pieces from two halves A, B (each k^5 classes, sorted) and, for k ≥ 40, one extra prime enumerated
  outside. A meet-in-the-middle sweep over a+b ∈ [L,U] ∪ [L+M, U+M] gives every n satisfying those s
  primes exactly once; each is then filtered by the remaining primes in (k,T) and its q recomputed.
  Every residue class is covered, so the list is complete; since every band has max q ≥ 5k, the maximum
  and the full list of maximisers follow. All arithmetic is exact (unsigned 128-bit).
* Band endpoints L_k = ⌈e^k⌉, U_k = ⌈e^(k+1)⌉ − 1 are computed with rational upper and lower bounds for
  e^k (Taylor sum + tail), no floating point (`code/bands.py`).
* Full lists of n with q ≥ 5k for every band: `logs/all_n_q_at_least_5k_k*.txt`.

## Checks

1. `code/check.py table_k20_41.txt`: exact endpoints, every listed n in its band, q recomputed from the
   literal big-integer product (n+1)…(n+k) — all pass.
2. Our program reproduces the published tables for k = 20…32 byte for byte (values and lists).
3. **Independent program** (`independent/`): written from scratch by a separate blind reviewer (Claude),
   without seeing our code; different decomposition (n = a + M_A·u, window search on u with a bucket
   index), threshold T = the claimed maximum. It was validated against a direct n-by-n search over the
   whole bands k = 20…23, and it returns exactly the same maximisers for every band 33…41.
4. A second split of primes (A = 4 primes, B = 5) for k = 33, 36 gives the same sets.

Running times (4 cores): k = 33…39 between 14 s and 4 min; k = 40: 3.5 min; k = 41: 16 min.

## Second session (independent recheck, 24 Dec 2026)

A separate Claude session, without the original run, rechecked the shipped files with its own Python script
(no code from this repository):

- Band endpoints ⌈e^k⌉ and ⌈e^(k+1)⌉ − 1 recomputed with 60-digit mpmath for k = 20…41: all equal the table.
- Every n in `logs/all_n_q_at_least_5k_k*.txt` lies in its band and has the stated q (recomputed by testing,
  for each prime p > k, whether n mod p < p − k); each band's maximum is ≥ 5k, and the maximum and full list of
  maximisers taken from these logs equal `table_k20_41.txt` in all 22 bands.
- Each `independent/out_k*_T*.txt` equals the subset of the corresponding log with q ≥ T (10 runs, k = 33…41).
- Its own CRT enumeration (largest primes in (k, 5k) until the modulus exceeds U_k, then filtering by the rest)
  gives exactly the logged lists for k = 20, 21, 22.

Not rechecked here: the C++ programs were not rerun (no compiler on that machine), so completeness for
k = 33…41 rests on the two programs described above, not on this recheck.

## Tools

Claude Opus (Anthropic) wrote the programs, ran them and wrote this text; a second Claude agent, blind
to our code, wrote and ran the independent check. No human checked the computation by hand.
