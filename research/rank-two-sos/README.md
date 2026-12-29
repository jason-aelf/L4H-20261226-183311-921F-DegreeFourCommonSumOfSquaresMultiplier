# Rank-two SOS certificates for Lavi's gaps

The quartic sum of the five principal four-by-four permanents multiplies each of the five gap polynomials to a sum of squares on the real two-row Gram-factor section with fifth column fixed to the first standard basis vector. Each of the other four columns and the representation vector are free.

The [Proof and certificate notes](one-fixed/notes.md) also give a symmetric degree-nine multiplier on all real two-row Gram factors. The [tensor argument](free-coordinates/rank-two-other-shapes.md) covers the three Specht blocks with more than two rows. The frozen degree-four question with all Gram-factor coordinates free remains open.

From the repository root, use Python 3.10 or later with assertions enabled.

```sh
python3 research/rank-two-sos/one-fixed/audit_one_fixed.py
```

The script reconstructs the exact coefficient identity for each of the four supplied Gram files. It uses the Python standard library.

Original documentation, verification code and Gram data in this directory are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
