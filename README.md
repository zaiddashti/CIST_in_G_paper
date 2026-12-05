# Construction and verification code

Code accompanying "An Enhanced Construction of Completely Independent
Spanning Trees in Dense Gaussian Networks" (Z. Hussain and F. AlAzemi).

Requires Python 3.9 or later; no third-party packages.

| File | Purpose | Manuscript |
|---|---|---|
| `lring_cist.py` | The proposed construction (Algorithm 1). Certifies that the two trees are spanning, edge-disjoint and inner-node-disjoint, that T2 = R(T1), and that the internal nodes are exactly J1 and J2; computes centers, centered depth and diameter and compares them with Theorem 5. | Sections IV, V, VI-E |
| `check_lring.py`, `model.py` | Independent verification with a separate coordinate model: wraparound formulas (Lemma 3), the edge list of G[J1] (Lemma 4), the tree property (Theorem 5), parent assignments and leaf-edge disjointness (Lemma 6), branch heights, the depth formula (Theorem 8) and complete independence. | Section VI-E |
| `pai_cist.py` | Implementation of the CIST pair of Pai et al. (IEEE TNSE 2022, Algorithms 1 and 2, Eqs. (1)-(7)), with certification and measured centered depth and diameter. | Section VI-B, Table IV |
| `pai_check_avg0.py` | Fidelity check: exact mean default-path length of Tapolcai's protection routing on the Pai et al. trees, to compare with Table IV of their paper. | Section VI-B |

## Usage

```bash
# proposed construction: certify every k in a range (depth, diameter, formula check)
python3 lring_cist.py --range 1 300
# one network, with the ownership map and the trees as CSV
python3 lring_cist.py --k 20 --picture --edges-csv trees_k20.csv

# independent lemma-by-lemma verification
python3 check_lring.py 2 120

# baseline of Pai et al.: certification, centered depth and diameter
python3 pai_cist.py --range 3 30
# fidelity check against Table IV of Pai et al. (expected 4.83, 7.38, ..., 52.73)
python3 pai_check_avg0.py
```

Each program stops with an error if any check fails.
