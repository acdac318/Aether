# Exact configuration searches

Run the commands below from the `source/` directory of the research source archive.

## Hydrogen placement in cubic ice

In the conventional eight-water cell, each O–O edge joins an oxygen in the first sublattice to one in the second. Choosing edges directed from the first to the second gives a set with exactly two edges per row and per column. Such sets are common bases of two partition matroids with capacities two. The binary decision diagram records the remaining row capacity and four column capacities. It rejects impossible prefixes and shares identical suffixes. A vectorized integer transformation finds the symmetry group.

Enumeration on the same host gave all 90 assignments, all 192 symmetry operations and the same four symmetry classes including their representatives and multiplicities. The diagram had 178 nodes including terminals. A 20-pair alternated cold-cache microbenchmark of ic_orbits gave 18.13 ms before and 6.43 ms after. These times cover topology generation only. Electronic structure and lattice relaxation were not evaluated in that test.

## Limited or exhaustive deuteration

For isotopeSweep, set maxDeuteriums to a positive integer to study configurations containing at most that many D sites. Omitting the key retains exhaustive enumeration. The bounded family has a zero-suppressed decision diagram with an implicit state indexed by remaining sites and remaining D budget. A zero budget leads directly to the all-H suffix. Unrestricted tails use contiguous integer ranges. This avoids creating nodes for forced H labels. Every requested pattern is still evaluated or reduced by a verified symmetry, and the original mass-monotonicity audit runs on all subsets of each pattern.

For 32 sites a request for up to two substitutions emits 529 masks. A full table would contain 4,294,967,296 patterns. These are different scientific requests. No estimate for full deuteration is returned by a partial sweep. Path counts still depend on the input permutations, and a converged action alone does not determine an absolute rate.

## Active-space screening

AVAS thresholds can lead to identical orbital coefficient matrices. Within a single restricted HF calculation, the activeSpace driver now checks the core, electron count, size, dtype and every ordered MO coefficient before reusing a successful CASCI result. The copied row records reusedCandidateIndex and retains its own selection metadata. An N₂/6-31G example with three AVAS thresholds and DMET-CAS needed three distinct solves for four candidates. No overlap threshold is used to infer equality.

Run the controls from the directory containing bridge and tests.

```sh
python tests/discrete_speed_99.py
```
