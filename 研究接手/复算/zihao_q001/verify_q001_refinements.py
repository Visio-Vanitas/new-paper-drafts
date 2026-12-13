"""Zero-dependency reproducible verification for Q001 (zihao) refinements.

Covers four finite checks using Python 3 standard library only:
  1. GoldbachSupport §6: N=62, K=4 exact 5-term audit under w_adv, two-sided
     tilde{Lambda}, and pairwise deletion w_del = 1 - P(m)P(n).
  2. GoldbachGeometry §6.3: K=101 sharp non-negative residue countermodel for
     sqrt(K)-normalized quadratic and Kloosterman twists at lambda_I = 0, plus
     exact symmetric w_adv cancellation across all j mod K.
  3. GoldbachSpectrum §2: Q-compression of the 3-block cubic trace at N=300 and
     N=600 (exact lock at Q > 2 X^2 vs aliasing below 0.2 N^2), plus the
     N=600, Q=64 congruence witness 90589 == 90653 (mod 64).
  4. GoldbachModels §6: Real-integer joint parity-adversary check (w_adv =
     1 - lambda(m)lambda(n)) across Central, Narrow, Geometry W_K, and
     Support B_K at N=50000.
"""

from __future__ import annotations

import argparse
import cmath
import math
from fractions import Fraction


def sieve_spf(limit: int) -> list[int]:
    spf = list(range(limit + 1))
    for i in range(2, math.isqrt(limit) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def factor_info(x: int, spf: list[int]) -> tuple[bool, list[int], int]:
    """Return (is_squarefree, distinct_primes_sorted, Omega_with_multiplicity)."""
    ps: list[int] = []
    omega = 0
    sqf = True
    while x > 1:
        p = spf[x]
        cnt = 0
        while x % p == 0:
            x //= p
            cnt += 1
            omega += 1
        if cnt > 1:
            sqf = False
        ps.append(p)
    return sqf, ps, omega


def singular_series(n: int) -> float:
    c2 = 0.6601618158468696
    res = 2.0 * c2
    t = n
    while t % 2 == 0:
        t //= 2
    p = 3
    while p * p <= t:
        if t % p == 0:
            res *= (p - 1) / (p - 2)
            while t % p == 0:
                t //= p
        p += 2
    if t > 2:
        res *= (t - 1) / (t - 2)
    return res


def check_support_n62() -> None:
    print("=== 1. GoldbachSupport §6: N=62, K=4 exact 5-term audit ===")
    N, K = 62, 4
    spf = sieve_spf(N)
    lo, hi = N // 3 + 1, (2 * N) // 3  # (20.67, 41.33] -> [21, 41]
    sqrtN = math.isqrt(N)

    def liouville(x: int) -> int:
        _, _, om = factor_info(x, spf)
        return -1 if (om % 2 == 1) else 1

    def prime_power_terms(x: int) -> list[tuple[str, int, int, float]]:
        # Returns list of (part in {'P','H','G'}, d, v, u(d,v))
        _, ps, om = factor_info(x, spf)
        lx = math.log(x)
        out = []
        for p in ps:
            pk = p
            while x % pk == 0:
                v = x // pk
                if v % K == 1:
                    t = math.log(pk) / lx
                    u = (math.log(p) / lx) * t * (2.0 * t - 1.0) ** 2
                    if pk == x and om == 1:
                        part = "P"
                    elif pk <= sqrtN:
                        part = "H"
                    else:
                        part = "G"
                    out.append((part, pk, v, u))
                pk *= p
        return out

    # Track exact weighted sums for each of the 9 pairs (part_m, part_n)
    parts = ["P", "H", "G"]
    orig = {(a, b): 0.0 for a in parts for b in parts}
    adv = {(a, b): 0.0 for a in parts for b in parts}
    tlam = {(a, b): 0.0 for a in parts for b in parts}
    wdel = {(a, b): 0.0 for a in parts for b in parts}

    for m in range(lo, hi + 1):
        if math.gcd(m, N) != 1:
            continue
        n = N - m
        tm = prime_power_terms(m)
        tn = prime_power_terms(n)
        w_pair = 1 - liouville(m) * liouville(n)
        is_pp = (spf[m] == m and spf[n] == n)
        w_d = 0 if is_pp else 1
        for pm, d1, v1, u1 in tm:
            h1 = 1 + liouville(N - d1)
            for pn, d2, v2, u2 in tn:
                h2 = 1 + liouville(N - d2)
                val = u1 * u2
                orig[(pm, pn)] += val
                adv[(pm, pn)] += w_pair * val
                tlam[(pm, pn)] += (h1 * h2) * val
                wdel[(pm, pn)] += w_d * val

    five = [("P", "H"), ("H", "P"), ("H", "H"), ("H", "G"), ("G", "H")]
    expected_adv = [2.0, 2.0, 2.0, 2.0, 2.0]
    expected_tlam = [0.0, 0.0, 0.0, 4.0, 4.0]
    for idx, key in enumerate(five):
        assert orig[key] > 0.0, f"Expected positive {key} at N=62, K=4"
        r_adv = adv[key] / orig[key]
        r_tlam = tlam[key] / orig[key]
        r_del = wdel[key] / orig[key]
        print(
            f"  {key[0]}{key[1]}: orig={orig[key]:.6f} | "
            f"w_adv/orig={r_adv:.1f} | tilde_Lam/orig={r_tlam:.1f} | w_del/orig={r_del:.1f}"
        )
        assert abs(r_adv - expected_adv[idx]) < 1e-12
        assert abs(r_tlam - expected_tlam[idx]) < 1e-12
        assert abs(r_del - 1.0) < 1e-12
    # At N=62, the only central Goldbach pair is 31+31 (excluded by (m, 62)=1).
    assert orig[("P", "P")] == 0.0
    for key in [("P", "G"), ("G", "P"), ("G", "G")]:
        assert abs(wdel[key] - orig[key]) < 1e-12
    print("  [PASS] N=62, K=4: w_adv scales all 5 terms by 2; tilde_Lam gives (0,0,0,4,4); w_del keeps all 8 composite terms exact.\n")


def check_geometry_twists() -> None:
    print("=== 2. GoldbachGeometry §6.3: K=101 sharp residue countermodel & symmetric w_adv ===")
    K = 101
    for name, phase_fn in [
        ("quadratic e(j^2/K)", lambda j: cmath.exp(2j * math.pi * ((j * j) % K) / K)),
        ("Kloosterman e((j+j^-1)/K)", lambda j: cmath.exp(2j * math.pi * ((j + pow(j, -1, K)) % K) / K)),
    ]:
        a = {j: phase_fn(j) for j in range(1, K)}
        # g(r) = K^{-1/2} sum_{j != 0} a_j e(j r / K)
        g = []
        for r in range(K):
            s = sum(a[j] * cmath.exp(2j * math.pi * ((j * r) % K) / K) for j in range(1, K))
            g.append(s / math.sqrt(K))
        sum_g = abs(sum(g))
        ms_g = sum(abs(v) ** 2 for v in g) / K
        max_g = max(abs(v) for v in g)
        assert sum_g < 1e-10
        assert abs(ms_g - (1.0 - 1.0 / K)) < 1e-10
        assert max_g <= 2.0 + 1e-10
        # Choose eta in {1, i} so mean square of Re(eta * g) >= ms_g / 2
        best_eta = 1.0 + 0j
        best_ms = -1.0
        for eta in (1.0 + 0j, 1j):
            ms_re = sum((eta * v).real ** 2 for v in g) / K
            if ms_re > best_ms:
                best_ms = ms_re
                best_eta = eta
        assert best_ms >= 0.5 * ms_g - 1e-12
        # Construct non-negative residue masses rho(0)=0, rho(r) = (1 + Re(eta*g(r))/2)/K
        rho = [0.0] + [(1.0 + 0.5 * (best_eta * g[r]).real) / K for r in range(1, K)]
        assert min(rho) >= -1e-15 and max(rho) <= 2.0 / K + 1e-15
        # Twisted sum T_twist = K^{-1/2} sum_{j != 0} a_j * sum_r rho(r) e(j r / K) = sum_r rho(r) g(r)
        twist = sum(rho[r] * g[r] for r in range(K))
        proj = (best_eta * twist).real
        lower = 0.25 - 1.5 / K
        print(
            f"  {name}: max|g|={max_g:.4f}, min(rho)={min(rho):.6f}, max(rho)*K={max(rho)*K:.4f}, "
            f"Re(eta*twist)={proj:.5f} >= {lower:.5f}"
        )
        assert proj >= lower

    # Verify exact symmetric w_adv cancellation for all j mod K at N=10000
    N = 10000
    spf = sieve_spf(N)
    L = math.log(N)
    sigma = L ** (-0.5)
    R_nar = 1.25
    D_val = (2 * N / 3) ** (R_nar * sigma)
    Kp = int(D_val) + 1
    while spf[Kp] != Kp or N % Kp == 0:
        Kp += 1
    # Use symmetric open/closed central window (N/3, 2N/3) to check exact cancellation
    lo = N // 3 + 1
    hi = N - lo
    buckets = [0] * Kp
    for m in range(lo, hi + 1):
        n = N - m
        sqm, psm, omm = factor_info(m, spf)
        sqn, psn, omn = factor_info(n, spf)
        if not (sqm and sqn and psm and psn):
            continue
        jm = 1 if (psm[0] > m ** sigma and psm[-1] > m ** (1.0 - R_nar * sigma)) else 0
        jn = 1 if (psn[0] > n ** sigma and psn[-1] > n ** (1.0 - R_nar * sigma)) else 0
        if jm and jn:
            ym = 1 if omm == 1 else -1
            yn = 1 if omn == 1 else -1
            w_adv = 1 - ((-1) ** omm) * ((-1) ** omn)
            r = (psm[-1] + psn[-1] - N) % Kp
            buckets[r] += w_adv * (ym * jn + jm * yn)
    assert all(b == 0 for b in buckets), f"Nonzero symmetric w_adv bucket: {buckets}"
    print(f"  N={N}, K={Kp}: symmetric w_adv (T_YJ + T_JY)(j/K) == 0 identically for all {Kp} frequencies.")
    print("  [PASS] GoldbachGeometry §6.3 checks passed.\n")


def check_spectrum_q_compression() -> None:
    print("=== 3. GoldbachSpectrum §2: Q > 2 X^2 compression & Gaussian witness ===")
    for N, exact_k in [(300, 16), (600, 18)]:
        spf = sieve_spf(N)

        def is_sqf(x: int) -> bool:
            sq, _, _ = factor_info(x, spf)
            return sq

        def is_prime(x: int) -> bool:
            return x >= 2 and spf[x] == x

        def lam_vm(x: int) -> float:
            if x < 2:
                return 0.0
            p = spf[x]
            t = x
            while t % p == 0:
                t //= p
            return math.log(p) if t == 1 else 0.0

        rows = [
            (n, N - n)
            for n in range(int(0.4 * N) + 1, N // 2)
            if n % 2 == 1 and (N - n) % 2 == 1 and is_sqf(n) and is_sqf(N - n)
        ]
        A, B0, C = rows[0::3], rows[1::3], rows[2::3]
        FA = [1.0 if is_prime(n) else 0.0 for n, _ in A]
        GA = [1.0 if is_prime(m) else 0.0 for _, m in A]
        GB0 = [1.0 if is_prime(m) else 0.0 for _, m in B0]
        FC = [1.0 if is_prime(n) else 0.0 for n, _ in C]
        u = sum(x * x for x in GB0)
        v = sum(x * x for x in FC)
        h = sum(x * y for x, y in zip(FA, GA))
        true_uvh = u * v * h

        ds = [d for d in range(3, N + 1, 2) if lam_vm(d) > 0.0]
        cs = [lam_vm(d) / math.sqrt(d) for d in ds]
        prods = [(d1 * d2, c1 * c2) for d1, c1 in zip(ds, cs) for d2, c2 in zip(ds, cs)]

        print(f"  N={N}: |A|={len(A)}, |B0|={len(B0)}, |C|={len(C)}, true uvh={true_uvh:.1f}")
        for k in [10, 12, 14, exact_k]:
            Q = 1 << k
            Q2 = Q >> 1
            cQ: dict[int, float] = {}
            cQ2: dict[int, float] = {}
            for prod, w in prods:
                r1 = prod & (Q - 1)
                cQ[r1] = cQ.get(r1, 0.0) + w
                r2 = prod & (Q2 - 1)
                cQ2[r2] = cQ2.get(r2, 0.0) + w

            def mat(R1: list[tuple[int, int]], R2: list[tuple[int, int]]) -> list[list[float]]:
                M = []
                for ni, _ in R1:
                    row = []
                    for _, mj in R2:
                        nm = ni * mj
                        val = 0.5 * (2.0 * cQ.get(nm & (Q - 1), 0.0) - cQ2.get(nm & (Q2 - 1), 0.0))
                        row.append(val * math.sqrt(ni * mj) / (math.log(ni) * math.log(mj)))
                    M.append(row)
                return M

            X1, X2, X3 = mat(A, B0), mat(C, B0), mat(C, A)
            # tr(X1 X2^T X3)
            tr = 0.0
            for i in range(len(A)):
                for j in range(len(B0)):
                    for r in range(len(C)):
                        tr += X1[i][j] * X2[r][j] * X3[r][i]
            ratio = tr / true_uvh
            print(f"    Q=2^{k:2d}={Q:6d} (Q/N^2={Q/(N*N):.3f}): tr={tr:10.3f} | ratio={ratio:8.4f}")
            if k == exact_k:
                assert abs(ratio - 1.0) < 1e-11, f"Expected exact 1.0 at Q=2^{k}"

    # Verify N=600, Q=64 Gaussian-kernel congruence witness: 90589 == 90653 (mod 64)
    spf_w = sieve_spf(1000)

    def is_odd_pp(x: int) -> bool:
        if x < 3 or x % 2 == 0:
            return False
        p = spf_w[x]
        while x % p == 0:
            x //= p
        return x == 1

    f_589 = [(d, 90589 // d) for d in range(3, 601, 2) if 90589 % d == 0 and 90589 // d <= 600 and is_odd_pp(d) and is_odd_pp(90589 // d)]
    f_653 = [(d, 90653 // d) for d in range(3, 601, 2) if 90653 % d == 0 and 90653 // d <= 600 and is_odd_pp(d) and is_odd_pp(90653 // d)]
    assert f_589 and f_653 and (90653 - 90589) == 64
    print(f"  Gaussian witness (N=600, Q=64): 90589={f_589[0][0]}*{f_589[0][1]} == 90653={f_653[0][0]}*{f_653[0][1]} (mod 64), gap=64.")
    print("  [PASS] GoldbachSpectrum §2 checks passed.\n")


def check_models_real_integers() -> None:
    print("=== 4. GoldbachModels §6: Real-integer parity adversary w_adv (N=50000) ===")
    N = 50000
    spf = sieve_spf(N)
    L = math.log(N)
    SN = singular_series(N)
    B = SN / L
    M = N * B / (3.0 * L)
    lo, hi = N // 3 + 1, (2 * N) // 3

    a_cut = 0.464
    T_par = 2.0 ** (-16)
    c_par = 0.5 - 16.0 * T_par

    def psi(x: float) -> float:
        if x <= c_par:
            return 1.0
        if x >= c_par + 8.0 * T_par:
            return 0.0
        return (c_par + 8.0 * T_par - x) / (8.0 * T_par)

    sigma = L ** (-0.5)
    R_nar = 1.25
    D_val = (2 * N / 3) ** (R_nar * sigma)
    Kp = int(D_val) + 1
    while spf[Kp] != Kp or N % Kp == 0:
        Kp += 1
    K2 = 32

    lam_t = lam_a = 0.0
    U_t = U_a = 0.0
    E0A_t = E0A_a = E0B = 0.0
    FeA_t = FeA_a = FeB = 0.0
    Tmix_t = Tmix_a = 0.0
    TKYJ_t = TKYJ_a = TKJJ_a = 0.0
    TBK_t = TBK_a = 0.0

    def bk_val(x: int, ps: list[int]) -> float:
        lx = math.log(x)
        tot = 0.0
        for p in ps:
            pk = p
            while x % pk == 0:
                v = x // pk
                if v % K2 == 1:
                    t = math.log(pk) / lx
                    tot += (math.log(p) / lx) * t * (2.0 * t - 1.0) ** 2
                pk *= p
        return tot

    for m in range(lo, hi + 1):
        n = N - m
        sqm, psm, omm = factor_info(m, spf)
        sqn, psn, omn = factor_info(n, spf)
        pm = (omm == 1)
        pn = (omn == 1)
        w_adv = 1 - ((-1) ** omm) * ((-1) ** omn)

        if pm and pn:
            lam_t += 1.0
            lam_a += w_adv

        if math.gcd(m, N) == 1:
            bm = bk_val(m, psm)
            bn = bk_val(n, psn)
            TBK_t += bm * bn
            TBK_a += w_adv * bm * bn

        if sqm and sqn and psm and psn:
            jm = 1 if (psm[0] > m ** sigma and psm[-1] > m ** (1.0 - R_nar * sigma)) else 0
            jn = 1 if (psn[0] > n ** sigma and psn[-1] > n ** (1.0 - R_nar * sigma)) else 0
            if jm and jn:
                ym = 1 if pm else -1
                yn = 1 if pn else -1
                Tmix_t += 0.5 * (ym * jn + jm * yn)
                Tmix_a += w_adv * 0.5 * (ym * jn + jm * yn)
                if (psm[-1] + psn[-1] - N) % Kp == 0:
                    TKYJ_t += ym * jn
                    TKYJ_a += w_adv * ym * jn
                    TKJJ_a += w_adv * jm * jn

        if sqm:
            lm = math.log(m)
            divs = [(1, 1)]
            for p in psm:
                divs += [(d * p, -mu) for d, mu in divs]
            Rm = sum(mu * psi(math.log(d) / lm) for d, mu in divs)
            has_wit = any(a_cut < math.log(d) / lm < 0.5 for d, _ in divs)
            qset = [p for p in psm if a_cut < math.log(p) / lm < 0.5]
            if len(qset) == 1 and len(psm) >= 2:
                q = qset[0]
                vdivs = [(1, 1)]
                for p in psm:
                    if p != q:
                        vdivs += [(d * p, -mu) for d, mu in vdivs]
                Zm = sum(mu * psi(math.log(d) / lm) for d, mu in vdivs)
                if pn:
                    U_t += Zm
                    U_a += w_adv * Zm
            if (not pm) and len(psm) >= 3 and (not has_wit):
                E0B += Rm
                if pn:
                    E0A_t += Rm
                    E0A_a += w_adv * Rm
            if len(psm) >= 3 and has_wit and len(qset) == 0:
                FeB += Rm
                if pn:
                    FeA_t += Rm
                    FeA_a += w_adv * Rm

    D_E0_a = (E0A_a - B * E0B) / M
    UFe_t = (U_t + FeA_t - B * FeB) / M
    UFe_a = (U_a + FeA_a - B * FeB) / M
    print(f"  N={N}, M={M:.2f}, K_prime={Kp}, K2={K2}:")
    print(f"    lambda_I:     true={lam_t/M:.5f} | adv={lam_a/M:.5f}")
    print(f"    E0_A_adv:     {E0A_a:.1f} (strictly 0 because E0 is odd-Omega only!)")
    print(f"    D(E0)_adv:    {D_E0_a:.5f} (< 0.9394 upper-sieve budget)")
    print(f"    U+D(F_empty): true={UFe_t:.5f} | adv={UFe_a:.5f} (> 0.210 threshold)")
    print(f"    T_mix:        true={Tmix_t/M:.5f} | adv={Tmix_a/M:.5f}")
    print(f"    T_K(Y,J)/JJ:  true={TKYJ_t/M:.5f} | adv_YJ={TKYJ_a/M:.5f}, adv_JJ={TKJJ_a/M:.5f}")
    print(f"    T(B_K,B_K):   true={TBK_t/M:.5f} | adv={TBK_a/M:.5f}")

    assert lam_a == 0.0
    assert E0A_a == 0.0
    assert D_E0_a < 0.9394
    assert UFe_a > 0.210
    assert Tmix_a == 0.0
    assert TKYJ_a == 0.0 and TKJJ_a == 0.0
    assert TBK_a / M < 0.1
    print("  [PASS] GoldbachModels §6 real-integer joint parity check passed.\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify Q001 (zihao) refinements.")
    parser.add_argument("--all", action="store_true", help="Run all four checks (default).")
    parser.add_argument("--support", action="store_true")
    parser.add_argument("--geometry", action="store_true")
    parser.add_argument("--spectrum", action="store_true")
    parser.add_argument("--models", action="store_true")
    args = parser.parse_args()
    run_all = args.all or not (args.support or args.geometry or args.spectrum or args.models)
    if run_all or args.support:
        check_support_n62()
    if run_all or args.geometry:
        check_geometry_twists()
    if run_all or args.spectrum:
        check_spectrum_q_compression()
    if run_all or args.models:
        check_models_real_integers()
    print("ALL_Q001_REFINEMENTS_PASS")


if __name__ == "__main__":
    main()
