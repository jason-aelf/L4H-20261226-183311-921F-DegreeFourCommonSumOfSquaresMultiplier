# Rank-two SOS certificates for Lavi's gaps

The quartic sum of the five principal four-by-four permanents is a common SOS multiplier for all five representation gaps on real two-row Gram factors with all five columns variable. The [proof and rational certificates](unrestricted/reduction.md) cover the \((4,1)\) and \((3,2)\) gaps by exact Gram identities. The [tensor argument](free-coordinates/rank-two-other-shapes.md) covers the other three gaps. The frozen problem in general rank remains open.

From the repository root, use Python 3.10 or later with assertions enabled.

```sh
python3 research/rank-two-sos/unrestricted/audit_frequency.py
```

## Earlier fixed-column certificates


The quartic sum of the five principal four-by-four permanents multiplies each of the five gap polynomials to a sum of squares on the real two-row Gram-factor section with fifth column fixed to the first standard basis vector. Each of the other four columns and the representation vector are free.

The [Proof and certificate notes](one-fixed/notes.md) also give a symmetric degree-nine multiplier on all real two-row Gram factors. The [tensor argument](free-coordinates/rank-two-other-shapes.md) covers the three Specht blocks with more than two rows.

From the repository root, use Python 3.10 or later with assertions enabled.

```sh
python3 research/rank-two-sos/one-fixed/audit_one_fixed.py
```

The script reconstructs the exact coefficient identity for each of the four supplied Gram files. It uses the Python standard library.

[RankTwoLift.lean](one-fixed/RankTwoLift.lean) verifies the row transformation and the fifth-power identity for any retained column and any weighted permutation sum. It was checked with Lean 4.35.0 and Mathlib revision `56a005855ea17e0b0958f73ec801ae140b0a1679` using trust level zero and `leanchecker`. The four Gram identities are verified by the Python script above.

Original documentation, verification code and Gram data in this directory are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
