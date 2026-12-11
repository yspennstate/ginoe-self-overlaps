"""Checks for the edge overlap comparison.

1. Fyodorov's complex edge density P_edge(sigma, delta) integrates over sigma > 0 to erfc(sqrt2 delta)/(2 pi).
2. Monte Carlo: law of (O-1)/sqrt(n) for eigenvalues of real and complex Ginibre matrices near the edge
   |z| = sqrt(n) + delta, delta in [d0, d1], at angles theta in [th0, th1] (upper half plane), compared with
   the prediction int P_edge(sigma, delta) d delta / int rho_edge(delta) d delta.
Usage: python edge_check.py N TRIALS SEED
"""
import sys
import numpy as np
from math import erfc, sqrt, pi, exp
from scipy import linalg, integrate


def p_edge(s, d):
    D = 1 - 2 * s * d
    e = erfc(sqrt(2) * d)
    br = (exp(-2 * d * d) / pi * (2 * s * s - D)
          - (4 * d * s * s - D * (2 * d + s)) * e / sqrt(2 * pi)
          + exp(2 * d * d) / 2 * (D * D - s * s) * e * e)
    return exp(-D * D / (2 * s * s)) * br / (2 * pi * s ** 5)


def rho_edge(d):
    return erfc(sqrt(2) * d) / (2 * pi)


def overlaps(M):
    w, vl, vr = linalg.eig(M, left=True, right=True)
    num = np.sum(np.abs(vl) ** 2, 0) * np.sum(np.abs(vr) ** 2, 0)
    den = np.abs(np.sum(vl.conj() * vr, 0)) ** 2
    return w, num / den


def main():
    n, trials, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    print("1. integral of P_edge over sigma vs rho_edge")
    for d in (-1.0, -0.5, 0.0, 0.5, 1.0):
        val, err = integrate.quad(lambda s: p_edge(s, d), 0, np.inf, limit=400)
        print(f"   delta={d:+.1f}: int={val:.10f}  rho={rho_edge(d):.10f}  diff={val - rho_edge(d):.2e}")
    d0, d1, th0, th1 = -0.5, 0.5, pi / 4, 3 * pi / 4
    rng = np.random.default_rng(seed)
    samples = {"real": [], "complex": []}
    for _ in range(trials):
        G = rng.standard_normal((n, n))
        H = (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))) / sqrt(2)
        for name, M in (("real", G), ("complex", H)):
            w, O = overlaps(M)
            r, th = np.abs(w) - sqrt(n), np.angle(w)
            k = (r >= d0) & (r <= d1) & (th >= th0) & (th <= th1)
            samples[name].extend(((O[k] - 1) / sqrt(n)).tolist())
    Z = integrate.quad(rho_edge, d0, d1)[0]
    edges = [0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, np.inf]
    pred = [integrate.dblquad(lambda s, d: p_edge(s, d), d0, d1, a, b)[0] / Z for a, b in zip(edges[:-1], edges[1:])]
    print(f"2. n={n} trials={trials} seed={seed} window delta in [{d0},{d1}], theta in [pi/4,3pi/4]")
    print(f"   counts: real {len(samples['real'])}, complex {len(samples['complex'])}")
    print("   bin            predicted   real      complex")
    for i, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        fr = np.mean([(a <= x < b) for x in samples["real"]])
        fc = np.mean([(a <= x < b) for x in samples["complex"]])
        print(f"   [{a:4.2f},{b:5.2f})   {pred[i]:.4f}      {fr:.4f}    {fc:.4f}")
    for name in samples:
        x = np.array(samples[name])
        print(f"   {name}: median {np.median(x):.4f}  mean log {np.mean(np.log(x)):.4f}")


if __name__ == "__main__":
    main()
