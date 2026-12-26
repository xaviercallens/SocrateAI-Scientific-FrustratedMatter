#!/usr/bin/env python3
"""Track H, control K1: exact P(|1 + a e^{i t2} + b e^{i t3} + c e^{i t5}| < r) for uniform phases, a = 0.9 2^-s, b = 0.8 3^-s,
c = 0.5 5^-s: grid on (t2, t3), closed form in t5. Written with AI assistance. Usage: k1_exact.py sigma r [grid]"""
import sys, numpy as np
s, r = float(sys.argv[1]), float(sys.argv[2]); g = int(sys.argv[3]) if len(sys.argv) > 3 else 6000
a, b, c = 0.9 * 2 ** -s, 0.8 * 3 ** -s, 0.5 * 5 ** -s
t = (np.arange(g) + 0.5) * 2 * np.pi / g; tot = 0.0
for t2 in t:
    u = np.abs(1 + a * np.exp(1j * t2) + b * np.exp(1j * t)); x = (r * r - u * u - c * c) / (2 * u * c)
    tot += np.sum(np.where(x >= 1, 1.0, np.where(x <= -1, 0.0, 1 - np.arccos(np.clip(x, -1, 1)) / np.pi)))
p = tot / (g * g); print(f"exact sigma = {s} r = {r} grid = {g}: P = {p:.6e}, log10 P = {np.log10(p):.4f}")
