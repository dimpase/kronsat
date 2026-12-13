# Kronecker all-triples positivity certificate

The original cochain matching leaves exactly $g(\lambda,\mu,\nu)$ degree-zero tables for every triple. The same-cut Gram and Schur return lives on the original coordinates. The signed age records have an actual infinite synthesis, including infinitely many negative exits on a literal two-table input with zero settled residual.

[Read the proof and resource bounds](PROOF.md)

- **Unrestricted exact use.** `ComplexCertificate.build(Source(shapes))` returns the positive labels, actual matching edges with their signs, and their triangular highest vectors. `CayleyCut` returns the exact channels of any requested finite age and the settled vector. The expanded proof producer can take exponential work.
- **One table and a polynomial-time interactive verifier.** `compiler.verify_survival` checks two committed ranks using the original signed Schur product. Its prover supplies `residues(prime)` and `layer(mask_index, coefficient_index, layer_index)`. Each layer supplies `split(parent, partial, degree)`, `children(parent, assignment, child_points)`, and `curve(child_points, degree)`. Messages for univariate polynomials are their field values at consecutive integer grid points from zero through the given degree. Challenges must be fresh. No large-input prover runtime is asserted.
- **One exact written signed history.** `tensor_receipt.checked_recurrence` verifies the canonical compressed return deterministically in the written size. `signed_lift` reads the original signed highest vector from a verified live return. `encode_history` uses reduced rational entries in a fixed ordering. A polynomial bound on existence of such a compact history for every table is still open.
- **An exact single-table fallback.** `schur_receipt.exact_survivor` uses the literal determinant factorization on trivial-rail triples and otherwise the streamed modular signed Schur calculation. The general branch has polynomial workspace and can take exponential time.

Run the independent exact replays with Python 3.11 or later.

```sh
python replay.py
python protocol_replay.py
python tensor_replay.py
sha256sum -c SHA256SUMS.txt
```

The first program compares the positive labels with character values, replays the full cochain signs and validates the Cayley receivers. The second checks the compiled transitions against direct coefficients and runs an original two-table public-coin receipt with two altered receipts. The third checks deterministic signed histories and returns the live coefficients on their original tables. The replay records are included.
