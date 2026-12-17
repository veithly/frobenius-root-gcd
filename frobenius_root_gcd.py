"""Count distinct prime-field polynomial roots without enumerating the field."""

from dataclasses import dataclass
from math import isqrt
from typing import Iterable

Poly = tuple[int, ...]


@dataclass(frozen=True, slots=True)
class RootCertificate:
    """Canonical polynomial, reduced Frobenius, Euclidean remainders, and monic GCD."""

    prime: int
    polynomial: Poly
    frobenius: Poly
    remainders: tuple[Poly, ...]
    root_polynomial: Poly

    @property
    def count(self) -> int:
        """Number of distinct roots. The zero polynomial vanishes everywhere."""
        return self.prime if not self.polynomial else len(self.root_polynomial) - 1


def _prime(p: int) -> bool:
    if type(p) is not int or p < 2:
        return False
    if p % 2 == 0:
        return p == 2
    return all(p % t for t in range(3, isqrt(p) + 1, 2))


def _trim(a: list[int]) -> Poly:
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def _norm(a: Iterable[int], p: int) -> Poly:
    values = []
    for x in a:
        if type(x) is not int:
            raise TypeError('integer coefficients required')
        values.append(x % p)
    return _trim(values)


def _minus(a: Poly, b: Poly, p: int) -> Poly:
    return _trim([((a[i] if i < len(a) else 0) -
                   (b[i] if i < len(b) else 0)) % p for i in range(max(len(a), len(b)))])


def _mul(a: Poly, b: Poly, p: int) -> Poly:
    if not a or not b:
        return ()
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] = (out[i+j] + x*y) % p
    return _trim(out)


def _rem(a: Poly, b: Poly, p: int) -> Poly:
    if not b:
        raise ZeroDivisionError('zero polynomial')
    a = list(a)
    inv = pow(b[-1], -1, p)
    while len(a) >= len(b):
        offset = len(a) - len(b)
        pivot = a[-1] * inv % p
        for i, x in enumerate(b):
            a[offset+i] = (a[offset+i] - pivot*x) % p
        while a and a[-1] == 0:
            a.pop()
    return tuple(a)


def _frobenius(f: Poly, p: int) -> Poly:
    """Return the remainder of x**p - x modulo nonzero f."""
    x = (0, 1)
    pow_x = _rem(x, f, p)
    out = _rem((1,), f, p)
    exponent = p
    while exponent:
        if exponent & 1:
            out = _rem(_mul(out, pow_x, p), f, p)
        exponent >>= 1
        if exponent:
            pow_x = _rem(_mul(pow_x, pow_x, p), f, p)
    return _rem(_minus(out, x, p), f, p)


def _monic(a: Poly, p: int) -> Poly:
    inverse = pow(a[-1], -1, p)
    return tuple(x * inverse % p for x in a)


def certify(coefficients: Iterable[int], prime: int) -> RootCertificate:
    """Construct an exact, replayable certificate for coefficients in ascending order."""
    p = prime
    if not _prime(p):
        raise ValueError('the modulus must be prime')
    f = _norm(coefficients, p)
    if not f:
        return RootCertificate(p, (), (), (), ())
    r = _frobenius(f, p)
    a, b = f, r
    trace = []
    while b:
        a, b = b, _rem(a, b, p)
        trace.append(b)
    return RootCertificate(p, f, r, tuple(trace), _monic(a, p))


def verify(certificate: RootCertificate) -> bool:
    """Check normalization, the Frobenius remainder, and the Euclidean trace."""
    if type(certificate) is not RootCertificate:
        return False
    c = certificate
    p = c.prime
    if not _prime(p):
        return False
    if any(type(x) is not tuple for x in
           (c.polynomial, c.frobenius, c.remainders, c.root_polynomial)):
        return False
    try:
        f = c.polynomial
        if f != _norm(f, p):
            return False
        if not f:
            return c.frobenius == c.remainders == c.root_polynomial == ()
        if c.frobenius != _norm(c.frobenius, p) or c.frobenius != _frobenius(f, p):
            return False
        a, b = f, c.frobenius
        for next_r in c.remainders:
            if not b or type(next_r) is not tuple or next_r != _norm(next_r, p):
                return False
            if _rem(a, b, p) != next_r:
                return False
            a, b = b, next_r
        return (not b and c.root_polynomial == _norm(c.root_polynomial, p) and
                c.root_polynomial == _monic(a, p))
    except (TypeError, ValueError, ZeroDivisionError):
        return False


def count_roots(coefficients: Iterable[int], prime: int) -> int:
    """Return the number of distinct residues where the polynomial vanishes."""
    return certify(coefficients, prime).count
