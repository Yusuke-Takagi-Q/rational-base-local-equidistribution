# Finite checks of proof identities

Run these commands from the repository root with Python 3.9 or newer. Use normal Python execution with assertions enabled. Some checks use a fixed pseudorandom seed to generate reproducible inputs. All arithmetic comparisons in these checks are exact.

| Command | Coverage | Expected case counts |
| --- | --- | --- |
| `python3 checks/check_energy_and_coding.py` | Lemma 12 phase runs, local products, and primitive heights. Lemma 15 round-trip decoding, prefix-free paths, list costs, and disjoint surviving windows within each grid. | 825 phase-run cases, 3,487 round trips |
| `python3 checks/check_prediction.py` | Lemma 14 shifted phases, sign averaging, signed carries, and conditional digit laws. Theorem 1 energy identities under removal of a power of $Q$. | 864 shifted phases, 864 sign averages, 17,061 conditional laws, 864 energy identities |
| `python3 checks/check_renewal_and_blocks.py` | Appendix A renewal and suffix-transfer formulas. Theorem 22 last-exit lists and count-preserving path exchanges. | 681 stopped-cylinder cases, 325 suffix transfers, 634 trails, 30 endpoint exchanges |
| `python3 checks/check_placement_and_orbits.py` | Proposition 29 placement witnesses and savings. Theorem 24 eventual length residues. Theorem 31 orbit differences, local products, and the Hamming bound. | 224 placement searches, 101 adjacent bad pairs, 1,600 residue cases, 390 orbit cases |

Each program exits successfully and prints a count summary when its assertions pass. The finite checks supplement the proofs in the [paper](../paper.pdf). For the exact numerical comparisons supporting Proposition 29 and the paper's tables, use the [main reproduction driver](../reproduce_43.py) as described in the [repository README](../README.md).
