#!/usr/bin/env python3
"""Free-growth rate r from the division-time distribution (Euler-Lotka).

Solves 2 * sum_k p_k exp(-r k dt) = 1 for the discrete distribution the CA
code uses (time step dt = 0.2 h): the 3-class histogram (his1..his3 over
12-18, 18-24, 24-30 h) or the shifted exponential T = Tmin + Exp(td - Tmin)
rounded to whole steps. Also gives the continuous shifted-exponential value
r from 2 lam exp(-r Tmin) / (lam + r) = 1 for comparison.

usage: euler_lotka.py hist [his1 his2 his3]
       euler_lotka.py shift_exp Tmin td
       euler_lotka.py normal td sd
"""
import sys, math
import numpy as np
from scipy.optimize import brentq
DT = 0.2

def pmf_hist(his=(0.64, 0.32, 0.04), istart=12, iend=30):
    part = int(round((iend - istart) / DT)); nph = part // 3
    w = np.r_[np.full(nph, his[0] / nph), np.full(nph, his[1] / nph), np.full(part - 2 * nph, his[2] / nph)]
    k = int(round(istart / DT)) - 1 + np.arange(1, part + 1)
    p = np.zeros(9001); p[k] = w
    return p / p.sum() if abs(p.sum() - 1) > 1e-12 else p

def pmf_shift_exp(tmin, td, kmax=9000):
    lam = 1 / (td - tmin); k = np.arange(kmax + 1, dtype=float)
    a = np.maximum(0, (k - 0.5) * DT - tmin); b = np.maximum(0, (k + 0.5) * DT - tmin)
    p = np.exp(-lam * a) - np.exp(-lam * b); p[0] = 0
    p[kmax] = math.exp(-lam * max(0, (kmax - 0.5) * DT - tmin))
    return p

def pmf_normal(td, sd, kmax=9000):
    from scipy.stats import norm
    k = np.arange(kmax + 1, dtype=float)
    c = norm.cdf(((k + 0.5) * DT - td) / sd) - norm.cdf(((k - 0.5) * DT - td) / sd)
    c[0] = 0; c[1] = norm.cdf((1.5 * DT - td) / sd); c[kmax] = 1 - norm.cdf(((kmax - 0.5) * DT - td) / sd)
    return c

def r_euler_lotka(p):
    k = np.arange(len(p)) * DT
    return brentq(lambda r: 2 * np.sum(p * np.exp(-r * k)) - 1, 1e-9, 5)

def report(p, label):
    mean = np.sum(p * np.arange(len(p))) * DT; r = r_euler_lotka(p)
    print(f'{label}: mean T = {mean:.4f} h, r = {r:.6f} 1/h, ln2/mean T = {math.log(2)/mean:.6f} 1/h, '
          f'doubling ln2/r = {math.log(2)/r:.4f} h')
    return r

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'normal':
        td, sd = float(sys.argv[2]), float(sys.argv[3])
        report(pmf_normal(td, sd), f'normal td={td} sd={sd} (discrete)')
    elif len(sys.argv) > 1 and sys.argv[1] == 'shift_exp':
        tmin, td = float(sys.argv[2]), float(sys.argv[3])
        report(pmf_shift_exp(tmin, td), f'shifted exponential Tmin={tmin} td={td} (discrete)')
        lam = 1 / (td - tmin)
        rc = brentq(lambda r: 2 * lam * math.exp(-r * tmin) / (lam + r) - 1, 1e-9, 5)
        print(f'  continuous: r = {rc:.6f} 1/h')
    else:
        his = tuple(float(v) for v in sys.argv[2:5]) if len(sys.argv) > 4 else (0.64, 0.32, 0.04)
        report(pmf_hist(his), f'histogram {his}')
