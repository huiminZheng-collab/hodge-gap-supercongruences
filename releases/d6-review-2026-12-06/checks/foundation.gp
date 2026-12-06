/* Independent PARI/GP zero-float audit of FULL-LAYER-CANDIDATE.md:
 * 1. Direct Mazur-measure formal power series f_0(X) -> h_t(X) -> H_k(Y - 3p/4)
 *    verifying (2.2) h_{iota(t)}(-3p/2 - X) == (-1)^(n+1) h_t(X) and wrong-parity coefficient vanishing;
 * 2. Supercritical prime-power tower checks of E_{j+1} == 0 (mod p^(2j)),
 *    D_{w^k}^{(j+1)} == 0 (mod p^(2j)), and D_{r^d}^{(j+1)}((-1)^d) == 0 (mod p^(2j)).
 */

default(breakloop, 0);

mazur_f0_poly(p, K, target_exp) = {
  my(extra = valuation(K!, p) + 3, M = target_exp + extra, modW = p^M, halfM = modW \ 2);
  my(inv2 = Mod(1, modW) / Mod(2, modW), mu = vector(K - 1, j, Mod(0, modW)));
  for(u = 1, modW - 1,
    if (u % p != 0,
      my(wt = if(2 * u < modW, inv2, -inv2), invu = Mod(1, modW) / Mod(u, modW), pw = invu);
      for(m = 1, K - 1,
        mu[m] += wt * pw;
        pw *= invu;
      );
    );
  );
  my(g = Ser(vector(K, idx,
    if(idx == 1, 0,
      my(m = idx - 1, v = lift(mu[m]));
      if(v > halfM, v -= modW);
      (-1)^(m - 1) * v / m
    )
  ), 'X, K));
  my(f_ser = exp(g), modOut = p^target_exp);
  return(vector(K, idx, Mod(polcoeff(f_ser, idx - 1), modOut)));
};

poly_shift_mod(coeffs, c_mod, sgn_x) = {
  my(K = #coeffs, out = vector(K, i, Mod(0, c_mod.mod)));
  for(m = 0, K - 1,
    my(fm = coeffs[m + 1]);
    for(j = 0, m,
      my(term = fm * binomial(m, j) * c_mod^(m - j));
      if (sgn_x == -1 && bittest(j, 0), term = -term);
      out[j + 1] += term;
    );
  );
  return(out);
};

series_mul_mod(a, b) = {
  my(K = #a, m = a[1].mod, out = vector(K, i, Mod(0, m)));
  for(i = 1, K,
    for(j = 1, K + 1 - i,
      out[i + j - 1] += a[i] * b[j];
    );
  );
  return(out);
};

series_inv_mod(a) = {
  my(K = #a, m = a[1].mod, inv0 = 1 / a[1], out = vector(K, i, Mod(0, m)));
  out[1] = inv0;
  for(k = 2, K,
    my(s = Mod(0, m));
    for(i = 2, k, s += a[i] * out[k + 1 - i]);
    out[k] = -s * inv0;
  );
  return(out);
};

series_pow_mod(a, e) = {
  my(K = #a, m = a[1].mod, res = vector(K, i, if(i == 1, Mod(1, m), Mod(0, m))), base = a, ex = e);
  while(ex > 0,
    if(bittest(ex, 0), res = series_mul_mod(res, base));
    ex >>= 1;
    if(ex > 0, base = series_mul_mod(base, base));
  );
  return(res);
};

interp_f0_poly(p, K, target_exp) = {
  /* Solve f_0(X + p) = G_p(X) * f_0(X) in Q[[X]] + O(X^K) with f_0(0) = 1:
   * Notice [X^{m}] (f_0(X+p) - f_0(X)) starts with m*p*c_m at order X^{m-1}!
   * Better yet: interpolate U_0(r) = f_0(p*r) over Q at r = 0..K-1 using polinterpolate!
   *Wait: f_0(X) has infinite degree, so over Z/p^W Z we interpolate at r = 0..M-1!
   */
  my(M = K + target_exp + 4, vf = valuation(M!, p), wexp = target_exp + K + vf + 2, modW = p^wexp);
  my(inv4 = Mod(1, modW) / Mod(4, modW), vals = vector(M), u0 = Mod(1, modW));
  vals[1] = u0;
  for(r = 0, M - 2,
    my(np = Mod(1, modW), dp = Mod(1, modW));
    for(j = 1, p - 1,
      np *= Mod(j + 2*p*r, modW) * Mod(j + p + 2*p*r, modW);
      dp *= Mod(j + p*r, modW)^2;
    );
    u0 = u0 * inv4^(p - 1) * np / dp;
    vals[r + 2] = u0;
  );
  my(deltas = vector(M), cur = vals);
  for(k = 1, M,
    deltas[k] = lift(cur[1]);
    cur = vector(M - k, i, cur[i + 1] - cur[i]);
  );
  my(afall = vector(M), rexp = vector(M));
  for(k = 0, M - 1,
    my(fk = k!, vk = valuation(fk, p), ufk = fk \ p^vk);
    if (deltas[k + 1] % p^vk != 0, error("Delta not divisible by p^vk"));
    rexp[k + 1] = wexp - vk;
    afall[k + 1] = lift(Mod(deltas[k + 1] \ p^vk, p^rexp[k + 1]) / Mod(ufk, p^rexp[k + 1]));
  );
  my(S1 = matrix(M, M));
  S1[1, 1] = 1;
  for(k = 1, M - 1,
    for(m = 1, k,
      S1[k + 1, m + 1] = S1[k, m] - (k - 1) * if(m + 1 <= k, S1[k, m + 1], 0);
    );
  );
  my(modOut = p^target_exp, fout = vector(K));
  for(m = 0, K - 1,
    my(nexp = target_exp + m, nmod = p^nexp, s = 0);
    for(k = m, M - 1,
      s = (s + S1[k + 1, m + 1] * afall[k + 1]) % nmod;
    );
    if (s % p^m != 0, error("f_0 coeff not p-integral at m=", m));
    fout[m + 1] = Mod((s \ p^m) % modOut, modOut);
  );
  return(fout);
};

check_mazur_tail_series() = {
  my(K = 8, target_exp = 8, refl_cnt = 0, par_cnt = 0);
  foreach([3, 5, 7, 11], p,
    my(n = (p - 1) \ 2, modOut = p^target_exp, f0 = interp_f0_poly(p, K, target_exp));
    if (p == 3,
      my(mf0 = mazur_f0_poly(3, 5, 4));
      for(m = 1, 5, if(lift(f0[m]) % 81 != lift(mf0[m]) % 81, error("GP Mazur vs interp mismatch")));
    );
    my(inv4 = Mod(1, modOut) / Mod(4, modOut), ht = vector(p - 1 - n));
    for(t = n + 1, p - 1,
      my(at_div_p = Mod(binomial(2*t, t) \ p, modOut) * inv4^t, cur = vector(K, i, at_div_p * f0[i]));
      for(i = 1, t,
        if (i != n + 1,
          my(nlin = vector(K, j, if(j==1, Mod(1, modOut), if(j==2, Mod(2, modOut)/Mod(2*i-1, modOut), Mod(0, modOut)))));
          cur = series_mul_mod(cur, nlin);
        );
        my(dlin = vector(K, j, if(j==1, Mod(1, modOut), if(j==2, Mod(1, modOut)/Mod(i, modOut), Mod(0, modOut)))));
        cur = series_mul_mod(cur, series_inv_mod(dlin));
      );
      ht[t - n] = cur;
    );
    my(c_shift = -Mod(3*p, modOut) / Mod(2, modOut));
    for(t = n + 1, p - 1,
      my(iot = p + n - t, lhs = poly_shift_mod(ht[iot - n], c_shift, -1), sgn = (-1)^(n + 1));
      for(j = 0, K - 1,
        my(pj = p^min(target_exp, K - j));
        if ((lift(lhs[j + 1]) - sgn * lift(ht[t - n][j + 1])) % pj != 0,
          error("GP (2.2) series mismatch p=", p, " t=", t, " j=", j)
        );
      );
      refl_cnt++;
    );
    my(c_cen = -Mod(3*p, modOut) / Mod(4, modOut));
    for(d = 2, 4,
      foreach([1, -1], eps,
        if ((-1)^(d*n) * eps^n == 1,
          my(eta = (-1)^d * eps);
          for(k = 0, 2,
            my(Htail = vector(K, j, Mod(0, modOut)));
            for(t = n + 1, p - 1,
              my(w1 = vector(K, j, if(j==1, Mod(t*(1+2*t), modOut), if(j==2, Mod(1+4*t, modOut), if(j==3, Mod(2, modOut), Mod(0, modOut))))));
              my(wk = series_pow_mod(w1, k), htd = series_pow_mod(ht[t - n], d), pr = series_mul_mod(wk, htd));
              my(sg = eps^t);
              for(j = 1, K, Htail[j] += sg * pr[j]);
            );
            my(Hcen = poly_shift_mod(Htail, c_cen, 1));
            for(m = 0, K - 3,
              my(pm = p^min(target_exp, K - m));
              if ((-1)^m != eta,
                if (lift(Hcen[m + 1]) % pm != 0,
                  error("GP wrong-parity coeff nonzero p=", p, " d=", d, " m=", m)
                );
              );
              par_cnt++;
            );
          );
        );
      );
    );
  );
  return([refl_cnt, par_cnt]);
};

check_supercritical_towers_gp() = {
  my(ord_t = 0, e_cnt = 0, dw_cnt = 0, drd_cnt = 0);
  my(ps = [3, 5, 7, 11], ms = [6, 4, 4, 3]);
  for(idx = 1, #ps,
    my(p = ps[idx], max_s = ms[idx], prec = 2*max_s, M = p^prec);
    for(d = 2, 6,
      foreach([1, -1], eps,
        my(u1 = Mod(1, p), v1 = 0, f1 = Mod(1, p));
        for(k = 1, p - 1,
          my(nm = 2*k - 1, dn = 2*k, vn = valuation(nm, p), vd = valuation(dn, p));
          if(vn > 0, nm \= p^vn; v1 += vn);
          if(vd > 0, dn \= p^vd; v1 -= vd);
          u1 = u1 * Mod(nm, p) / Mod(dn, p);
          if(v1 == 0, f1 += u1^d * eps^k);
        );
        if (f1 != Mod(0, p),
          ord_t++;
          my(need_rd = ((-1)^d == eps));
          my(F = vector(max_s + 1), Sw1 = vector(max_s + 1), Sw2 = vector(max_s + 1), Srd = vector(max_s + 1));
          F[1] = Mod(1, M); Sw1[1] = Mod(0, M); Sw2[1] = Mod(0, M); Srd[1] = Mod(0, M);
          my(ua = Mod(1, M), va = 0, a0 = Mod(0, M), a1 = Mod(0, M), a2 = Mod(0, M), ard = Mod(0, M));
          my(cur_s = 1, next_pow = p);
          for(k = 0, p^max_s - 1,
            if(k > 0,
              my(nm = 2*k - 1, dn = 2*k, vn = valuation(nm, p), vd = valuation(dn, p));
              if(vn > 0, nm \= p^vn; va += vn);
              if(vd > 0, dn \= p^vd; va -= vd);
              ua = ua * Mod(nm, M) / Mod(dn, M);
            );
            my(dv = d * va);
            if(dv < prec,
              my(wt = ua^d * p^dv);
              if(eps == -1 && bittest(k, 0), wt = -wt);
              a0 += wt;
              my(wv = Mod(k, M) * (1 + 2*Mod(k, M)));
              a1 += wv * wt;
              a2 += wv^2 * wt;
              if(need_rd, ard += Mod(k, M)^d * wt);
            );
            if(k + 1 == next_pow,
              F[cur_s + 1] = a0; Sw1[cur_s + 1] = a1; Sw2[cur_s + 1] = a2; Srd[cur_s + 1] = ard;
              cur_s++; next_pow *= p;
            );
          );
          for(j = 1, max_s - 1,
            my(tmod = p^(2*j));
            if(lift(F[j + 2]*F[j] - F[j + 1]^2) % tmod != 0,
              error("GP E_{j+1} fail p=", p, " d=", d, " eps=", eps, " j=", j)
            );
            e_cnt++;
            if(lift(F[j + 1]*Sw1[j + 2] - F[j + 2]*Sw1[j + 1]) % tmod != 0,
              error("GP D_w fail p=", p, " d=", d, " eps=", eps, " j=", j)
            );
            if(lift(F[j + 1]*Sw2[j + 2] - F[j + 2]*Sw2[j + 1]) % tmod != 0,
              error("GP D_{w^2} fail p=", p, " d=", d, " eps=", eps, " j=", j)
            );
            dw_cnt += 2;
            if(need_rd,
              if(lift(F[j + 1]*Srd[j + 2] - F[j + 2]*Srd[j + 1]) % tmod != 0,
                error("GP D_{r^d} fail p=", p, " d=", d, " j=", j)
              );
              drd_cnt++;
            );
          );
        );
      );
    );
  );
  return([ord_t, e_cnt, dw_cnt, drd_cnt]);
};

{
  my(r1 = check_mazur_tail_series(), r2 = check_supercritical_towers_gp());
  printf("GP_MAZUR_SERIES_AUDIT tail_reflections=%d centered_parity_coeffs=%d FAILURES=0\n", r1[1], r1[2]);
  printf("GP_SUPERCRITICAL_P2S_AUDIT ordinary_towers=%d E_assertions=%d Dw_assertions=%d Drd_assertions=%d COUNTEREXAMPLES=0\n",
         r2[1], r2[2], r2[3], r2[4]);
  quit(0);
}
