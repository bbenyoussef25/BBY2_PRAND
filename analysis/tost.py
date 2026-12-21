"""Paper 4 v26 (review R07/R08): equivalence of a test mean to a reference mean within a relative margin.
theta = mu_test / mu_ref - 1, H0: theta <= -d or theta >= d, H1: -d < theta < d, alpha = 0.05.
Two one-sided Welch tests of the linear contrasts mu_test - (1-d) mu_ref > 0 and (1+d) mu_ref - mu_test > 0,
each with its own Satterthwaite degrees of freedom, so the uncertainty of the reference mean is included.
p_TOST = max of the two one-sided p values. 90 % interval of theta by Fieller's theorem (Welch df).
Equivalence over several endpoints is claimed only if every endpoint passes (intersection-union test, no
multiplicity adjustment needed)."""
import numpy as np
from scipy import stats

def _contrast(ma, va, na, mb, vb, nb, c):
    # one-sided test of ma - c*mb > 0 (or the negative), Welch-Satterthwaite df
    est = ma - c * mb
    wa, wb = va / na, c * c * vb / nb
    se = np.sqrt(wa + wb)
    df = (wa + wb) ** 2 / (wa ** 2 / (na - 1) + wb ** 2 / (nb - 1))
    return est, se, df

def tost_rel(ma, sa, na, mb, sb, nb, d=0.01):
    va, vb = sa * sa, sb * sb
    e1, s1, df1 = _contrast(ma, va, na, mb, vb, nb, 1 - d)       # mu_a - (1-d) mu_b > 0
    e2, s2, df2 = _contrast(ma, va, na, mb, vb, nb, 1 + d)       # mu_a - (1+d) mu_b < 0
    p_lo = stats.t.sf(e1 / s1, df1)
    p_hi = stats.t.cdf(e2 / s2, df2)
    # Welch test of a difference
    se = np.sqrt(va / na + vb / nb)
    dfw = (va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    p_w = 2 * stats.t.sf(abs(ma - mb) / se, dfw)
    # Fieller 90 % interval for rho = mu_a / mu_b (independent samples)
    tq = stats.t.ppf(0.95, dfw)
    A = mb * mb - tq * tq * vb / nb; B = -2 * ma * mb; C = ma * ma - tq * tq * va / na
    disc = B * B - 4 * A * C
    lo, hi = ((-B - np.sqrt(disc)) / (2 * A), (-B + np.sqrt(disc)) / (2 * A)) if A > 0 and disc > 0 else (np.nan, np.nan)
    return dict(theta=ma / mb - 1, p_tost=max(p_lo, p_hi), p_lo=p_lo, p_hi=p_hi, p_welch=p_w,
                ci90=(lo - 1, hi - 1))

def tost_samples(a, b, d=0.01):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return tost_rel(a.mean(), a.std(ddof=1), len(a), b.mean(), b.std(ddof=1), len(b), d)

if __name__ == '__main__':
    rng = np.random.default_rng(1)
    a = rng.normal(100.2, 1, 20); b = rng.normal(100, 1, 20)
    print(tost_samples(a, b))
