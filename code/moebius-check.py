"""moebius-check.py

The Lovasz-Schrijver step of the paper (Lemma 4 and Remark 6) for small primes.

Let p = 1 mod 3, Q the set of nonzero squares and C the set of nonzero cubes in F_p.
For rho in PGL(2, p), acting on F_p u {inf}, we count the rho with

  mode "main":   rho({0, inf} u C) is contained in Q      (used in the proof of Theorem 2), and
  mode "strong": rho({inf} u C) is contained in Q          (used in Remark 6; no condition at 0).

The Weil bound shows that no such rho exists for p > 25 (main) and p > 27 (strong); this script
checks the remaining primes p = 7, 13, 19 and, as a consistency check, some larger ones.

Usage:  python moebius-check.py [pmax]      (default pmax = 110)
Output: one line "p mode count" per prime and mode; count = 0 means no such rho.
"""
import sys


def primes_1_mod_3(pmax):
    return [p for p in range(7, pmax + 1)
            if p % 3 == 1 and all(p % d for d in range(2, int(p ** 0.5) + 1))]


def count_main(p):
    # rho(z) = (a z + b)/(c z + d). rho(0) = b/d and rho(inf) = a/c must be nonzero squares,
    # so a, b, c, d are all nonzero; scale so that d = 1. Then b in Q, a/c in Q, a - b c != 0.
    Q = {x * x % p for x in range(1, p)}
    C = sorted({pow(x, 3, p) for x in range(1, p)})
    inv = [0] + [pow(x, -1, p) for x in range(1, p)]
    count = 0
    for b in Q:
        for c in range(1, p):
            for a in range(1, p):
                if (a - b * c) % p == 0 or a * inv[c] % p not in Q:
                    continue
                if all((c * z + 1) % p != 0 and (a * z + b) * inv[(c * z + 1) % p] % p in Q for z in C):
                    count += 1
    return count


def count_strong(p):
    # rho(inf) = a/c in Q, so c != 0; scale so that c = 1. Then a in Q and a d - b != 0.
    Q = {x * x % p for x in range(1, p)}
    C = sorted({pow(x, 3, p) for x in range(1, p)})
    inv = [0] + [pow(x, -1, p) for x in range(1, p)]
    count = 0
    for a in Q:
        for b in range(p):
            for d in range(p):
                if (a * d - b) % p == 0:
                    continue
                if all((z + d) % p != 0 and (a * z + b) * inv[(z + d) % p] % p in Q for z in C):
                    count += 1
    return count


if __name__ == "__main__":
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 110
    for p in primes_1_mod_3(pmax):
        print(p, "main", count_main(p), flush=True)
        print(p, "strong", count_strong(p), flush=True)
