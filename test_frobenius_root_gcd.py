from dataclasses import replace
from itertools import product
from random import Random
import unittest

from frobenius_root_gcd import RootCertificate, certify, count_roots, verify


def literal_eval(poly, x, p):
    return sum(c * pow(x, i, p) for i, c in enumerate(poly)) % p


class RootTests(unittest.TestCase):
    def comparison(self, f, p):
        c = certify(f, p)
        self.assertTrue(verify(c))
        expect = {x for x in range(p) if literal_eval(f, x, p) == 0}
        self.assertEqual(c.count, len(expect))
        actual = {x for x in range(p) if literal_eval(c.root_polynomial, x, p) == 0}
        self.assertEqual(actual, expect)

    def test_exhaustive_small_fields(self):
        for p in (2, 3, 5, 7):
            base = range(min(p, 4))
            for f in product(base, repeat=4):
                self.comparison(f, p)

    def test_seeded_broad_polynomials(self):
        rng = Random(10932)
        for _ in range(1600):
            p = rng.choice((2, 3, 5, 7, 11, 13, 17, 19, 31, 47, 59, 97))
            coeffs = [rng.randrange(-2 * p, 3 * p) for _ in range(rng.randrange(13))]
            self.comparison(coeffs, p)

    def test_zero_constants_repeated(self):
        for p in (2, 3, 5, 7, 29, 1009):
            self.assertEqual(count_roots(iter(()), p), p)
            for f in ([3*p, 0, -p], [1, 0], [-8,12,-6,1], [0,-1,0,0,0,1]):
                self.comparison(f, p)

    def test_large_modulus(self):
        p = 65537
        c = certify([10, -7, 1], p)
        self.assertEqual(c.count, 2)
        self.assertTrue(verify(c))
        self.assertEqual(c.root_polynomial, (10,p-7,1))
        self.assertEqual(c.polynomial, (10,p-7,1))

    def test_invalid_inputs(self):
        for p in (False, -1, 1, 9, 15, 1105, 3.0):
            with self.assertRaises(ValueError):
                certify([1, 2], p)
        with self.assertRaises(TypeError):
            certify([1, False], 5)

    def test_tampering(self):
        c = certify([1, -2, 0, 1], 7)
        self.assertTrue(c.remainders)
        self.assertFalse(verify(None))
        self.assertFalse(verify(replace(c, prime=4)))
        self.assertFalse(verify(replace(c, polynomial=c.polynomial + (0,))))
        self.assertFalse(verify(replace(c, frobenius=(0,))))
        self.assertFalse(verify(replace(c, remainders=c.remainders[:-1])))
        self.assertFalse(verify(replace(c, remainders=((),)+c.remainders)))
        self.assertFalse(verify(replace(c, root_polynomial=(37,))))
        self.assertFalse(verify(RootCertificate(3, (), (1,), (), ())))


if __name__ == '__main__':
    unittest.main()
