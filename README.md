# Frobenius Root GCD

Count distinct roots of an integer polynomial in a prime field, without
testing every residue. Coefficients are listed from degree zero upward.

```py
>>> from frobenius_root_gcd import certify, count_roots, verify
>>> count_roots([1, 0, 1], 5)
2
>>> count_roots([1, 0, 1], 3)
0
>>> cert = certify([-8, 12, -6, 1], 11)  # (x - 2)^3
>>> cert.count, cert.root_polynomial, verify(cert)
(1, (9, 1), True)
>>> count_roots([0, 5], 5)
5

```

For nonzero input, the certificate's monic root polynomial is the gcd of
the input and `x**p - x`.  The latter polynomial is the product of the
distinct linear factors corresponding to all residues. The gcd degree
therefore counts distinct roots and is insensitive to multiplicities.
The zero polynomial vanishes at every residue; its certificate uses empty
polynomials. Nonzero constant polynomials have no roots.

Binary polynomial exponentiation only takes remainders modulo the input,
so the degree-`p` polynomial is never constructed. The verifier repeats
these bounded-degree operations, checks each Euclidean remainder, and
checks the final monic normalization. It verifies the canonical input
stored in the certificate; callers should compare it to their intended
polynomial if passing certificates across a trust boundary. Moduli are
verified by exact trial division, which can dominate runtime for very
large primes. Classical polynomial multiplication targets moderate
degrees, not high-degree or cryptographic-sized computation.

Python 3.10+, standard library only. MIT licensed.
Run tests with `python3 -B -m unittest -q`, examples with
`python3 -B -m doctest README.md`. The suite includes 2,209
independent exhaustive or seeded differential cases against literal
residue enumeration.
