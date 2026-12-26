#!/usr/bin/env python3
"""Track D: root of sum_{p = 2,3 mod 5} arctan(p^(-sigma)) = pi/2 - arctan|tau|, tau = -(2 + sqrt(10 - 2 sqrt 5))/(sqrt 5 - 1).
Primes up to P by sieve, remainder bounded: 0 < sum_{p > P} arctan(p^-s) < sum_{n > P} n^-s < P^(1-s)/(s-1).
Written with AI assistance. Usage: exact_root.py [P]"""
import sys, mpmath as mp
mp.mp.dps = 30
P = int(sys.argv[1]) if len(sys.argv) > 1 else 2_000_000
sv = bytearray([1]) * (P + 1); sv[0] = sv[1] = 0
for i in range(2, int(P ** 0.5) + 1):
    if sv[i]: sv[i * i::i] = bytearray(len(sv[i * i::i]))
pr = [p for p in range(2, P + 1) if sv[p] and p % 5 in (2, 3)]
tau = -(2 + mp.sqrt(10 - 2 * mp.sqrt(5))) / (mp.sqrt(5) - 1); target = mp.pi / 2 - mp.atan(abs(tau))
def S(s): return mp.fsum(mp.atan(mp.mpf(p) ** (-s)) for p in pr)
def root(extra):   # extra = 0 (lower sum) or the remainder bound (upper sum)
    lo, hi = mp.mpf("2.2"), mp.mpf("2.6")
    for _ in range(60):
        m = (lo + hi) / 2
        if S(m) + (mp.mpf(P) ** (1 - m) / (m - 1) if extra else 0) > target: lo = m
        else: hi = m
    return lo
a, b = root(False), root(True)
print(f"tau = {mp.nstr(tau, 15)}, target pi/2 - arctan|tau| = {mp.nstr(target, 15)}, primes used: {len(pr)} (<= {P})")
print(f"root between {mp.nstr(a, 14)} and {mp.nstr(b, 14)}")
