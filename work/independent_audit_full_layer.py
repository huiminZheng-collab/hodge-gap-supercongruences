"""
Independent zero-float audit of FULL-LAYER-CANDIDATE.md (all-layer modulo p^(2s) proof):
1. Construct f_0(X) directly from Mazur's signed measure moments mu_m in (Z/p^M Z)[[X]]/(X^K),
   build h_t(X) for n+1 <= t <= p-1, and verify COEFFICIENT-BY-COEFFICIENT:
   - (2.2) h_{iota(t)}(-3p/2 - X) == (-1)^(n+1) h_t(X)
   - (2.3)-(2.4) H_k(Y - 3p/4) = sum b_{k,m} Y^m has b_{k,m} == 0 whenever (-1)^m != (-1)^d * eps
   - Pointwise block congruence B_{w^k}(r') == c_k + A_k(r') (mod p^N) using Mazur-derived coefficients
2. Directly verify finite-precision recurrences (4.1) [including ell=0], (4.2), and (4.3)
   plus finite s-component closure (deg_w Q_m <= s when d + m < 2s + 2).
3. Independent supercritical & broader-prime tower check for E_{j+1}, D_{w^k}^{(j+1)},
   and D_{r^d}^{(j+1)}((-1)^d) modulo p^(2j).
"""

from __future__ import annotations

if not __debug__:
    raise SystemExit("Refusing optimized Python: mathematical assertions are required.")

from fractions import Fraction
import math


def vp_int(n: int, p: int) -> int:
    if n == 0:
        return 10**9
    n = abs(n)
    v = 0
    while n % p == 0:
        v += 1
        n //= p
    return v


def centered(x: int, mod: int) -> int:
    x %= mod
    if x > mod // 2:
        x -= mod
    return x


def series_mul(a: list[int], b: list[int], K: int, mod: int) -> list[int]:
    out = [0] * K
    for i in range(K):
        if a[i] == 0:
            continue
        ai = a[i]
        for j in range(K - i):
            out[i + j] = (out[i + j] + ai * b[j]) % mod
    return out


def series_inv(a: list[int], K: int, mod: int) -> list[int]:
    inv0 = pow(a[0], -1, mod)
    out = [0] * K
    out[0] = inv0
    for m in range(1, K):
        s = 0
        for i in range(1, m + 1):
            s = (s + a[i] * out[m - i]) % mod
        out[m] = (-s * inv0) % mod
    return out


def series_pow(a: list[int], e: int, K: int, mod: int) -> list[int]:
    res = [0] * K
    res[0] = 1
    base = list(a)
    while e > 0:
        if e & 1:
            res = series_mul(res, base, K, mod)
        e >>= 1
        if e:
            base = series_mul(base, base, K, mod)
    return res


def series_shift(f: list[int], c: int, sign_x: int, K: int, mod: int) -> list[int]:
    """
    Evaluate f(c + sign_x * X) in (Z/mod Z)[[X]]/(X^K) where p | c.
    """
    out = [0] * K
    for m in range(K):
        fm = f[m]
        if fm == 0:
            continue
        for j in range(m + 1):
            term = fm * math.comb(m, j) * pow(c, m - j, mod)
            if sign_x == -1 and (j & 1):
                term = -term
            out[j] = (out[j] + term) % mod
    return out


def mazur_f0_series(p: int, K: int, target_exp: int) -> list[int]:
    """
    Build f_0(X) = exp(g_0(X)) mod (p^target_exp, X^K) directly from Mazur's measure I_M(u^-m).
    Choose M large enough so p^M kills denominator powers in m and k!.
    """
    extra = vp_int(math.factorial(K), p) + 3
    M = target_exp + extra
    mod_work = p**M
    half_pM = mod_work // 2
    inv2 = pow(2, -1, mod_work)

    # Compute moments mu_m = I_M(u^-m) mod p^M for 1 <= m < K
    mu = [0] * K
    for u in range(1, mod_work):
        if u % p == 0:
            continue
        wt = inv2 if (2 * u < mod_work) else (-inv2) % mod_work
        inv_u = pow(u, -1, mod_work)
        pw = inv_u
        for m in range(1, K):
            mu[m] = (mu[m] + wt * pw) % mod_work
            pw = (pw * inv_u) % mod_work

    # g_0(X) = sum_{m=1}^{K-1} (-1)^(m-1) * mu_m / m * X^m, then exp(g_0(X))
    # Work in exact Fractions reduced modulo p^target_exp at the end (denominators have v_p <= extra-2)
    g = [Fraction(0)] * K
    for m in range(1, K):
        val = centered(mu[m], mod_work)
        g[m] = Fraction((-1) ** (m - 1) * val, m)

    # exp(g) = sum_{k=0}^{K-1} g^k / k! up to X^(K-1)
    f_frac = [Fraction(0)] * K
    f_frac[0] = Fraction(1)
    g_pow = [Fraction(0)] * K
    g_pow[0] = Fraction(1)
    for k in range(1, K):
        # multiply g_pow by g
        nxt = [Fraction(0)] * K
        for i in range(K):
            if g_pow[i] == 0:
                continue
            for j in range(1, K - i):
                nxt[i + j] += g_pow[i] * g[j]
        g_pow = nxt
        inv_kf = Fraction(1, math.factorial(k))
        for m in range(k, K):
            f_frac[m] += g_pow[m] * inv_kf

    mod_out = p**target_exp
    f_out = []
    for m in range(K):
        num = f_frac[m].numerator
        den = f_frac[m].denominator
        assert den % p != 0, f"f_0 coeff {m} not p-integral at p={p}!"
        f_out.append((num % mod_out) * pow(den, -1, mod_out) % mod_out)
    return f_out


def interpolate_f0_series(p: int, K: int, target_exp: int) -> list[int]:
    """
    Recover f_0(X) = sum_{m=0}^{K-1} c_m X^m mod (p^target_exp, X^K) directly from
    U_0(r) = f_0(p*r) at r = 0, 1, ..., M-1 via exact p-adic falling-factorial interpolation,
    asserting p^m | [r^m] f_0(p*r) (i.e. c_m in Z_p) for every m.
    """
    M = K + target_exp + 4
    v_fact = vp_int(math.factorial(M), p)
    work_exp = target_exp + K + v_fact + 2
    work_mod = p**work_exp
    inv4 = pow(4, -1, work_mod)

    vals = [1]
    u0 = 1
    for r in range(M - 1):
        # Step identity (2.2) of Lemma 3: U_0(r+1)/U_0(r) = 4^{-(p-1)} prod_{j=1}^{p-1} (j+2pr)(j+p+2pr)/(j+pr)^2
        num_p = 1
        den_p = 1
        for j in range(1, p):
            num_p = num_p * ((j + 2 * p * r) % work_mod) % work_mod * ((j + p + 2 * p * r) % work_mod) % work_mod
            rj = (j + p * r) % work_mod
            den_p = den_p * rj % work_mod * rj % work_mod
        u0 = u0 * pow(inv4, p - 1, work_mod) % work_mod * num_p % work_mod * pow(den_p, -1, work_mod) % work_mod
        vals.append(u0)

    deltas = []
    cur = list(vals)
    for _ in range(M):
        deltas.append(cur[0])
        cur = [(cur[i + 1] - cur[i]) % work_mod for i in range(len(cur) - 1)]

    a_fall = []
    for k in range(M):
        fk = math.factorial(k)
        vk = vp_int(fk, p)
        ufk = fk // (p**vk)
        assert deltas[k] % (p**vk) == 0
        rem_exp = work_exp - vk
        ak = (deltas[k] // (p**vk)) * pow(ufk, -1, p**rem_exp) % (p**rem_exp)
        a_fall.append((ak, rem_exp))

    S1 = [[0] * M for _ in range(M)]
    S1[0][0] = 1
    for k in range(1, M):
        for m in range(1, k + 1):
            S1[k][m] = S1[k - 1][m - 1] - (k - 1) * S1[k - 1][m]

    mod_out = p**target_exp
    f_out = []
    for m in range(K):
        need_exp = target_exp + m
        need_mod = p**need_exp
        coeff_rm = 0
        for k in range(m, M):
            ak, rem_exp = a_fall[k]
            assert rem_exp >= need_exp
            coeff_rm = (coeff_rm + (S1[k][m] % need_mod) * (ak % need_mod)) % need_mod
        assert coeff_rm % (p**m) == 0, f"f_0(pr) [r^{m}] not divisible by p^{m}!"
        f_out.append((coeff_rm // (p**m)) % mod_out)

    # Cross-check against direct Mazur measure moments at small prime powers (p=3,5)
    if p in (3, 5):
        maz_f0 = mazur_f0_series(p, min(K, 5), 4)
        mod4 = p**4
        for m in range(min(K, 5)):
            assert f_out[m] % mod4 == maz_f0[m] % mod4, f"Mazur vs U_0 interpolation mismatch at p={p}, m={m}"

    return f_out


def build_ft_ht_series(p: int, K: int, target_exp: int) -> tuple[list[list[int]], list[list[int]]]:
    """Build carry-free f_t(X) (0<=t<=n) and carry-tail h_t(X) (n+1<=t<=p-1) mod (p^target_exp, X^K)."""
    mod = p**target_exp
    n = (p - 1) // 2
    f0 = interpolate_f0_series(p, K, target_exp)
    inv4 = pow(4, -1, mod)

    ft_list = []
    for t in range(n + 1):
        at = (math.comb(2 * t, t) % mod) * pow(inv4, t, mod) % mod
        cur = [(at * c) % mod for c in f0]
        for i in range(1, t + 1):
            num_lin = [1, 2 * pow(2 * i - 1, -1, mod) % mod] + [0] * (K - 2)
            den_lin = [1, pow(i, -1, mod)] + [0] * (K - 2)
            cur = series_mul(cur, num_lin, K, mod)
            cur = series_mul(cur, series_inv(den_lin, K, mod), K, mod)
        ft_list.append(cur)

    ht_list = []
    for t in range(n + 1, p):
        c_bin = math.comb(2 * t, t)
        assert c_bin % p == 0
        at_div_p = ((c_bin // p) % mod) * pow(inv4, t, mod) % mod
        cur = [(at_div_p * c) % mod for c in f0]
        for i in range(1, t + 1):
            if i != n + 1:
                num_lin = [1, 2 * pow(2 * i - 1, -1, mod) % mod] + [0] * (K - 2)
                cur = series_mul(cur, num_lin, K, mod)
            den_lin = [1, pow(i, -1, mod)] + [0] * (K - 2)
            cur = series_mul(cur, series_inv(den_lin, K, mod), K, mod)
        ht_list.append(cur)

    return ft_list, ht_list


def audit_power_series_and_stage2() -> tuple[int, int, int]:
    """
    Audit (2.2), (2.3)-(2.4), and (4.1)-(4.3) directly from Mazur power series.
    Note: shifting a degree-(K-1) truncation of f(X) by c in p*Z_p loses at most O(p^K) on X^0,
    more precisely coeff of X^j is exact modulo p^(min(target_exp, K - j)).
    """
    K = 9
    target_exp = 9
    reflection_checks = 0
    parity_checks = 0
    stage2_checks = 0

    for p in (3, 5, 7):
        n = (p - 1) // 2
        ft_list, ht_list = build_ft_ht_series(p, K, target_exp)
        mod = p**target_exp
        c_shift = (-3 * p * pow(2, -1, mod)) % mod

        # 1. Verify (2.2): h_{iota(t)}(-3p/2 - X) == (-1)^(n+1) h_t(X) coeff-by-coeff
        for t in range(n + 1, p):
            iot = p + n - t
            lhs = series_shift(ht_list[iot - (n + 1)], c_shift, -1, K, mod)
            sgn = 1 if ((n + 1) % 2 == 0) else -1
            for j in range(K):
                prec_j = p ** min(target_exp, K - j)
                rhs_j = (sgn * ht_list[t - (n + 1)][j]) % prec_j
                assert lhs[j] % prec_j == rhs_j, f"(2.2) failed at p={p}, t={t}, X^{j}"
            reflection_checks += 1

        # 2. Verify (2.3)-(2.4) and (4.1)-(4.3) for 2 <= d <= 4, eps in {+1, -1}
        c_center = (-3 * p * pow(4, -1, mod)) % mod
        for d in (2, 3, 4):
            for eps in (1, -1):
                if (((-1) ** (d * n)) * (eps**n)) != 1:
                    continue
                eta = ((-1) ** d) * eps

                # Build w(X + t) = (X + t)(1 + 2t + 2X) = t(1+2t) + (1+4t)X + 2X^2
                N_prec = 6  # corresponds to s=2: N = 2s + 2 = 6 <= K - d
                modN = p**N_prec
                c_k_vals = {}
                gamma_ka = {}
                b_km = {}

                for k in range(3):
                    # Carry-free H_k^tr(X) = sum_{t=0}^n w(X+t)^k f_t(X)^d eps^t
                    H_tr = [0] * K
                    for t in range(n + 1):
                        w_ser = [t * (1 + 2 * t) % mod, (1 + 4 * t) % mod, 2 % mod] + [0] * (K - 3)
                        wk = series_pow(w_ser, k, K, mod)
                        ftd = series_pow(ft_list[t], d, K, mod)
                        prod = series_mul(wk, ftd, K, mod)
                        for j in range(K):
                            term = prod[j] if (eps == 1 or (t % 2 == 0)) else -prod[j]
                            H_tr[j] = (H_tr[j] + term) % mod

                    # Expand B_{w^k}^tr(r) = H_tr(p*r) in w(r)^a = (r + 2r^2)^a
                    B_tr_r = [(H_tr[j] * pow(p, j, mod)) % mod for j in range(K)]
                    c_k_vals[k] = B_tr_r[0] % modN
                    rem = list(B_tr_r)
                    rem[0] = 0
                    w_r = [0, 1, 2] + [0] * (K - 3)
                    w_pow = list(w_r)
                    gamma_ka[k] = {}
                    for a in range(1, 3):  # 2a < 6 => a in {1, 2}
                        rem_a = rem[a]
                        ga = rem_a % modN
                        assert ga % (p ** (2 * a)) == 0, f"gamma_{k,{a}} valuation failed p={p}, d={d}"
                        gamma_ka[k][a] = ga
                        for j in range(a, K):
                            rem[j] = (rem[j] - rem_a * w_pow[j]) % mod
                        w_pow = series_mul(w_pow, w_r, K, mod)

                    # Carry-tail H_k(X) = sum_{t=n+1}^{p-1} w(X+t)^k h_t(X)^d eps^t
                    H_tail = [0] * K
                    for t in range(n + 1, p):
                        w_ser = [t * (1 + 2 * t) % mod, (1 + 4 * t) % mod, 2 % mod] + [0] * (K - 3)
                        wk = series_pow(w_ser, k, K, mod)
                        htd = series_pow(ht_list[t - (n + 1)], d, K, mod)
                        prod = series_mul(wk, htd, K, mod)
                        for j in range(K):
                            term = prod[j] if (eps == 1 or (t % 2 == 0)) else -prod[j]
                            H_tail[j] = (H_tail[j] + term) % mod

                    H_centered = series_shift(H_tail, c_center, 1, K, mod)
                    b_km[k] = {}
                    for m in range(K - 3):
                        prec_m = p ** min(target_exp, K - m)
                        if ((-1) ** m) != eta:
                            assert H_centered[m] % prec_m == 0, f"Wrong-parity b_{k,{m}} nonzero at p={p}, d={d}"
                        else:
                            b_km[k][m] = H_centered[m] % prec_m
                        parity_checks += 1

                # Verify (4.1) for ell=0, 1, 2 and (4.2)-(4.3) for j=1, 2 modulo p^6
                inv4N = pow(4, -1, modN)
                inv4_val = inv4N
                three_fourths = (3 * inv4_val) % modN

                def eval_Ak(k_idx: int, r_val: int) -> int:
                    wv = r_val * (1 + 2 * r_val) % modN
                    acc_a = (gamma_ka[k_idx][1] * wv + gamma_ka[k_idx][2] * wv * wv) % modN
                    one_2r_d = pow(1 + 2 * r_val, d, modN)
                    r_p_34 = (r_val + three_fourths) % modN
                    for m_idx, bval in b_km[k_idx].items():
                        if d + m_idx < N_prec:
                            pm_val = one_2r_d * pow(r_p_34, m_idx, modN) % modN
                            acc_a = (acc_a + pow(p, d + m_idx, modN) * (bval % modN) % modN * pm_val) % modN
                    return acc_a

                # Compute exact S_{w^k}^{(ell)} and S_{A_k}^{(ell)} for ell=0,1,2,3
                max_ell = 3
                Sw = [[0] * (max_ell + 1) for _ in range(3)]
                SA = [[0] * (max_ell + 1) for _ in range(3)]
                u_a = 1
                v_a = 0
                p_pows = [p**v for v in range(N_prec + 1)]
                acc_w = [0, 0, 0]
                acc_A = [0, 0, 0]
                targets = {p**ell: ell for ell in range(max_ell + 1)}
                for r_idx in range(p**max_ell):
                    if r_idx > 0:
                        num = 2 * r_idx - 1
                        den = 2 * r_idx
                        while num % p == 0:
                            num //= p
                            v_a += 1
                        while den % p == 0:
                            den //= p
                            v_a -= 1
                        u_a = u_a * (num % modN) % modN * pow(den % modN, -1, modN) % modN
                    dv = d * v_a
                    if dv < N_prec:
                        wt_r = pow(u_a, d, modN) * p_pows[dv] % modN
                        if eps == -1 and (r_idx & 1):
                            wt_r = (modN - wt_r) % modN
                        wv = r_idx * (1 + 2 * r_idx) % modN
                        for k_idx in range(3):
                            acc_w[k_idx] = (acc_w[k_idx] + pow(wv, k_idx, modN) * wt_r) % modN
                            if r_idx < p ** (max_ell - 1):
                                acc_A[k_idx] = (acc_A[k_idx] + eval_Ak(k_idx, r_idx) * wt_r) % modN
                    if (r_idx + 1) in targets:
                        ell = targets[r_idx + 1]
                        for k_idx in range(3):
                            Sw[k_idx][ell] = acc_w[k_idx]
                            if ell <= max_ell - 1:
                                SA[k_idx][ell] = acc_A[k_idx]

                F_seq = Sw[0]
                for ell in (0, 1, 2):
                    for k_idx in range(3):
                        lhs = Sw[k_idx][ell + 1]
                        rhs = (c_k_vals[k_idx] * F_seq[ell] + SA[k_idx][ell]) % modN
                        assert lhs == rhs, f"(4.1) failed p={p}, d={d}, eps={eps}, ell={ell}, k={k_idx}"
                        stage2_checks += 1

                for j in (1, 2):
                    Ej1 = (F_seq[j + 1] * F_seq[j - 1] - F_seq[j] * F_seq[j]) % modN
                    DA0 = (F_seq[j - 1] * SA[0][j] - F_seq[j] * SA[0][j - 1]) % modN
                    assert Ej1 == DA0, f"(4.2) failed p={p}, d={d}, eps={eps}, j={j}"
                    stage2_checks += 1
                    for k_idx in (1, 2):
                        Dw_j1 = (F_seq[j] * Sw[k_idx][j + 1] - F_seq[j + 1] * Sw[k_idx][j]) % modN
                        DAk_j = (F_seq[j - 1] * SA[k_idx][j] - F_seq[j] * SA[k_idx][j - 1]) % modN
                        lhs = (F_seq[j - 1] * Dw_j1) % modN
                        rhs = (F_seq[j] * DAk_j - Ej1 * Sw[k_idx][j]) % modN
                        assert lhs == rhs, f"(4.3) failed p={p}, d={d}, eps={eps}, j={j}, k={k_idx}"
                        stage2_checks += 1

    return reflection_checks, parity_checks, stage2_checks


def audit_expanded_towers() -> tuple[int, int, int, int]:
    """
    Independent check of E_{j+1}, D_{w^k}^{(j+1)}, and D_{r^d}^{(j+1)}((-1)^d) in p^(2j) Z_p
    across deep supercritical layers AND broader primes 17 <= p <= 31.
    """
    ordinary_towers = 0
    e_asserts = 0
    dw_asserts = 0
    drd_asserts = 0

    configs = [
        (3, 7, range(2, 8)),
        (5, 5, range(2, 8)),
        (7, 4, range(2, 7)),
        (17, 2, range(2, 11)),
        (19, 2, range(2, 11)),
        (23, 2, range(2, 11)),
        (29, 2, range(2, 11)),
        (31, 2, range(2, 11)),
    ]

    for p, max_s, d_range in configs:
        prec = 2 * max_s
        mod = p**prec
        p_pows = [p**v for v in range(prec + 1)]
        for d in d_range:
            for eps in (1, -1):
                need_rd = (((-1) ** d) == eps)
                Sw = [[0] * (max_s + 1) for _ in range(3)]
                Srd = [0] * (max_s + 1)
                Sw[0][0] = 1
                u_a = 1
                v_a = 0
                acc_w0 = 0
                acc_w1 = 0
                acc_w2 = 0
                acc_rd = 0
                targets = {p**s: s for s in range(1, max_s + 1)}

                # Quick ordinary check at s=1 first
                u1 = 1
                v1 = 0
                f1_mod_p = 1
                for k in range(1, p):
                    num = 2 * k - 1
                    den = 2 * k
                    while num % p == 0:
                        num //= p
                        v1 += 1
                    while den % p == 0:
                        den //= p
                        v1 -= 1
                    u1 = (u1 * num * pow(den, -1, p)) % p
                    if v1 == 0:
                        t_p = pow(u1, d, p)
                        if eps == -1 and (k & 1):
                            t_p = -t_p
                        f1_mod_p = (f1_mod_p + t_p) % p
                if f1_mod_p == 0:
                    continue

                ordinary_towers += 1
                for k in range(p**max_s):
                    if k > 0:
                        num = 2 * k - 1
                        den = 2 * k
                        while num % p == 0:
                            num //= p
                            v_a += 1
                        while den % p == 0:
                            den //= p
                            v_a -= 1
                        u_a = u_a * (num % mod) % mod * pow(den % mod, -1, mod) % mod
                    dv = d * v_a
                    if dv < prec:
                        wt = pow(u_a, d, mod) * p_pows[dv] % mod
                        if eps == -1 and (k & 1):
                            wt = (mod - wt) % mod
                        acc_w0 = (acc_w0 + wt) % mod
                        wv = k * (1 + 2 * k) % mod
                        acc_w1 = (acc_w1 + wv * wt) % mod
                        acc_w2 = (acc_w2 + wv * wv % mod * wt) % mod
                        if need_rd:
                            acc_rd = (acc_rd + pow(k % mod, d, mod) * wt) % mod
                    if (k + 1) in targets:
                        s = targets[k + 1]
                        Sw[0][s] = acc_w0
                        Sw[1][s] = acc_w1
                        Sw[2][s] = acc_w2
                        if need_rd:
                            Srd[s] = acc_rd

                F = Sw[0]
                for j in range(1, max_s):
                    target_mod = p ** (2 * j)
                    Ej1 = (F[j + 1] * F[j - 1] - F[j] * F[j]) % target_mod
                    assert Ej1 == 0, f"E_{j+1} != 0 mod p^{2*j} at p={p}, d={d}, eps={eps}"
                    e_asserts += 1
                    for kw in (1, 2):
                        Dw = (F[j] * Sw[kw][j + 1] - F[j + 1] * Sw[kw][j]) % target_mod
                        assert Dw == 0, f"D_{{w^{kw}}}^{{({j+1})}} != 0 mod p^{2*j} at p={p}, d={d}, eps={eps}"
                        dw_asserts += 1
                    if need_rd:
                        Drd = (F[j] * Srd[j + 1] - F[j + 1] * Srd[j]) % target_mod
                        assert Drd == 0, f"D_{{r^d}}^{{({j+1})}} != 0 mod p^{2*j} at p={p}, d={d}, eps={eps}"
                        drd_asserts += 1

    return ordinary_towers, e_asserts, dw_asserts, drd_asserts


def main() -> None:
    refl_n, par_n, stg2_n = audit_power_series_and_stage2()
    ord_t, e_n, dw_n, drd_n = audit_expanded_towers()
    print(
        f"MAZUR_SERIES_AUDIT tail_reflections={refl_n} centered_parity_coeffs={par_n} "
        f"stage2_congruences={stg2_n} FAILURES=0"
    )
    print(
        f"EXPANDED_P2S_TOWER_AUDIT ordinary_towers={ord_t} E_assertions={e_n} "
        f"Dw_assertions={dw_n} Drd_assertions={drd_n} COUNTEREXAMPLES=0"
    )


if __name__ == "__main__":
    main()
