/* Independent PARI/GP zero-float verifier for D6-ALL-LAYER-P5S-UNCONDITIONAL.md */
default(breakloop, 0);

FAILURES = 0;
req(cond, msg) = {
  if(!cond,
    FAILURES++;
    error(Str("GP CHECK FAILED: ", msg));
  );
};

coeff_s_shift_gp(s_vec, k, m_lim) = {
  if(k < 1, return(0));
  sum(j = 1, min(k, m_lim), s_vec[j] * (-1)^(k - j) * binomial(k - 1, j - 1));
};

compute_v_gp(max_q) = {
  my(M_max = max(2 * max_q + 6, 20), s, psi, v, rem);
  s = vector(M_max, i, 0);
  s[1] = 1;
  for(m = 2, M_max - 1,
    rem = coeff_s_shift_gp(s, m + 1, m - 1) + 2 * coeff_s_shift_gp(s, m, m - 1) + coeff_s_shift_gp(s, m - 1, m - 1) - (1 / 4) * s[m - 1];
    s[m] = rem / (m - 1);
  );
  psi = vector(M_max, i, 0);
  for(i = 1, M_max,
    for(j = 1, M_max - i,
      for(k = 1, M_max - i - j,
        psi[i + j + k] += s[i] * s[j] * s[k];
      );
    );
  );
  v = vector(max_q + 1, i, 0);
  for(q = 1, max_q,
    v[q + 1] = sum(j = 0, q, binomial(q, j) * 2^j * psi[q + j + 1]) / 2;
  );
  [psi, v];
};

compute_f0_gp(p, deg, prec) = {
  my(M = prec + deg + 2, max_idx = p * (M - 1) + 1, alpha, dd, nc, poly, prd);
  alpha = vector(max_idx + 1, i, 1);
  for(k = 1, max_idx, alpha[k + 1] = alpha[k] * (2 * k - 1) / (2 * k));
  dd = vector(M, r, alpha[p * (r - 1) + 1] / alpha[r]);
  nc = vector(M); nc[1] = dd[1];
  for(step = 1, M - 1,
    forstep(i = M, step + 1, -1, dd[i] = (dd[i] - dd[i - 1]) / (p * step));
    req(valuation(dd[step + 1], p) >= 0, "Non-integral f0 divided diff");
    nc[step + 1] = dd[step + 1];
  );
  poly = Pol(Mod(0, p^prec), 'X);
  prd = Pol(Mod(1, p^prec), 'X);
  for(k = 0, M - 1,
    poly = (poly + Mod(nc[k + 1], p^prec) * prd) % ('X^(deg + 1));
    prd = (prd * ('X - Mod(p * k, p^prec))) % ('X^(deg + 1));
  );
  poly;
};

rational_newton_gp(vals) = {
  my(D = #vals - 1, dd = vals, nc = vector(D + 1), poly = Pol(0, 'r), prd = Pol(1, 'r));
  nc[1] = dd[1];
  for(step = 1, D,
    forstep(i = D + 1, step + 1, -1, dd[i] = (dd[i] - dd[i - 1]) / step);
    nc[step + 1] = dd[step + 1];
  );
  for(k = 0, D,
    poly += nc[k + 1] * prd;
    prd *= ('r - k);
  );
  poly;
};

eval_RpL_gp(p, L, z_val) = {
  my(ML = (p^L - 1) \ 2);
  prod(u = 1, ML, z_val - u + 1/2) / prod(j = 0, ML, z_val - j);
};

/* [SCOPE 1/5] & [SCOPE 3/5]: Unified series H_q(pr) and (EF-ALL) mod p^12 */
{
  my(pv = compute_v_gp(20), psi = pv[1], v_seq = pv[2], ps = [3, 5, 7, 11, 13], N = 12, deg_x = 11, s1_cnt = 0, s3_cnt = 0);
  for(ip = 1, #ps,
    my(p = ps[ip], md = p^N, n = (p - 1) \ 2, sgn = (-1)^n, mq = p + 2, M_nodes = 16, max_idx = p * M_nodes + p, alpha, f0, f0_6, Ut6);
    alpha = vector(max_idx + 1, i, 1);
    for(k = 1, max_idx, alpha[k + 1] = alpha[k] * (2 * k - 1) / (2 * k));
    f0 = compute_f0_gp(p, deg_x, N);
    f0_6 = (f0^6) % ('X^(deg_x + 1));
    Ut6 = vector(p);
    for(t = 0, p - 1,
      my(nt = Pol(Mod(1, md), 'X), dt = Pol(Mod(1, md), 'X), rt);
      for(i = 0, t - 1,
        nt = (nt * ('X + Mod(i + 1/2, md))) % ('X^(deg_x + 1));
        dt = (dt * ('X + Mod(i + 1, md))) % ('X^(deg_x + 1));
      );
      rt = Pol(Ser(nt, 'X, deg_x + 1) / Ser(dt, 'X, deg_x + 1), 'X);
      Ut6[t + 1] = (f0_6 * (rt^6 % ('X^(deg_x + 1)))) % ('X^(deg_x + 1));
    );
    for(q = 0, mq,
      my(vals, poly_q, b_vec, l1_val, exp_val);
      vals = vector(M_nodes, r_i,
        my(r = r_i - 1);
        sum(t = 0, p - 1, ((p * r + t) * (1 + 2 * (p * r + t)))^q * (alpha[p * r + t + 1] / alpha[r + 1])^6)
      );
      poly_q = rational_newton_gp(vals);
      for(s_hi = 12, M_nodes - 1,
        req(valuation(polcoeff(poly_q, s_hi, 'r), p) >= 12, "High coeff not mod p^12 zero");
      );
      b_vec = vector(12, s_i, Mod(polcoeff(poly_q, s_i - 1, 'r), md));
      if(q <= 6,
        my(hq_full = Pol(Mod(0, md), 'X), lam);
        for(t = 0, p - 1,
          my(wt = Mod(t * (1 + 2 * t), md) + Mod(1 + 4 * t, md) * 'X + Mod(2, md) * 'X^2);
          hq_full = (hq_full + ((wt^q % ('X^(deg_x + 1))) * Ut6[t + 1])) % ('X^(deg_x + 1));
        );
        lam = vector(12, s_i, polcoeff(hq_full, s_i - 1, 'X) * Mod(p^(s_i - 1), md));
        req(lam == b_vec, Str("Lemma 1.1 mismatch p=", p, " q=", q));
        s1_cnt++;
      );
      l1_val = sum(s = 2, 11, b_vec[s + 1] * Mod(psi[s + 1] / 2, md));
      exp_val = Mod(sgn * p^2 * v_seq[q + 1], md);
      req(l1_val == exp_val, Str("(EF-ALL) mod p^12 mismatch p=", p, " q=", q));
      s3_cnt++;
    );
  );
  printf("[SCOPE 1/5] GP_UNIFIED_FULL_BLOCK_SERIES_MOD_P12 pairs_checked=%d FAILURES=%d\n", s1_cnt, FAILURES);
  printf("[SCOPE 3/5] GP_EF_ALL_MOD_P12_ACROSS_PRIMES rows_checked=%d FAILURES=%d\n", s3_cnt, FAILURES);
}

/* [SCOPE 2/5]: Tower factorization (2.5) and inner-pole residue separation (2.4) */
{
  my(ps = [3, 5, 7], z_pts = [1/4, 3/8, -5/8], id_cnt = 0);
  for(ip = 1, #ps,
    my(p = ps[ip], n = (p - 1) \ 2, sgn = (-1)^n);
    for(L = 1, 2,
      for(iz = 1, #z_pts,
        my(zt = z_pts[iz], lhs, rhs = sgn, lim_k = (p^(L + 1)) \ 2, hp = p^(L + 1) / 2);
        lhs = p * eval_RpL_gp(p, L + 1, p * zt) / eval_RpL_gp(p, L, zt);
        for(k = 1, lim_k,
          if(k % p != 0, rhs *= (k + p * zt - hp) / (k - p * zt));
        );
        req(lhs == rhs, Str("Eq (2.5) failed p=", p, " L=", L));
        id_cnt++;
      );
    );
    my(ML1 = (p^2 - 1) \ 2, Rp2, wz = 'W * (1 + 2 * 'W));
    Rp2 = prod(u = 1, ML1, 'W - u + 1/2) / prod(j = 0, ML1, 'W - j);
    for(q = 0, 2,
      my(res_inf = p^2 * polcoeff(Ser(subst(wz^q * Rp2^3, 'W, 1 / 'U), 'U, 4), 1), res_in = 0);
      for(k = 0, ML1,
        res_in += p^2 * polcoeff(Ser(subst(wz^q * Rp2^3, 'W, k + 'Y), 'Y, 4), -1);
      );
      req(res_in == res_inf, Str("Eq (2.4) inner residue mismatch p=", p, " q=", q));
      id_cnt++;
    );
  );
  printf("[SCOPE 2/5] GP_TOWER_FACTORIZATION_AND_INNER_RESIDUES identity_checks=%d FAILURES=%d\n", id_cnt, FAILURES);
}

/* [SCOPE 4/5]: Shifted filtration certificates for p in {3, 5} */
{
  my(pv = compute_v_gp(15), v_seq = pv[2], v2 = v_seq[3], ps = [3, 5], chk = 0);
  for(ip = 1, #ps,
    my(p = ps[ip], n = (p - 1) \ 2, alpha = vector(8 * p + 1, i, 1), Wmat = matrix(7, 7), c_tr = vector(3), g2 = vector(3));
    for(k = 1, 8 * p, alpha[k + 1] = alpha[k] * (2 * k - 1) / (2 * k));
    for(r = 0, 6, for(a = 0, 6, Wmat[r + 1, a + 1] = (r * (1 + 2 * r))^a));
    for(q = 0, 2,
      my(bv = vector(7, r_i, my(r = r_i - 1); sum(t = 0, n, ((p * r + t) * (1 + 2 * (p * r + t)))^q * (alpha[p * r + t + 1] / alpha[r + 1])^6))~);
      my(cf = matsolve(Wmat, bv));
      c_tr[q + 1] = cf[1]; g2[q + 1] = cf[3];
    );
    req(valuation(c_tr[3] - v2 * c_tr[2], p) >= 1, "c2 - v2*c1 failed");
    req(valuation(g2[3] - v2 * g2[2], p) >= 5, "gamma_{2,2} - v2*gamma_{1,2} failed");
    chk += 2;
    my(S = matrix(4, 7));
    for(j = 0, 3,
      my(al = 1);
      for(r = 0, p^j - 1,
        if(r > 0, al *= (2 * r - 1) / (2 * r));
        my(wr = r * (1 + 2 * r), al6 = al^6);
        for(k = 0, 6, S[j + 1, k + 1] += wr^k * al6);
      );
    );
    for(j = 1, 3,
      for(k = 2, 6,
        my(Dwk = S[j, 1] * (S[j + 1, k + 1] - v_seq[k + 1] * S[j + 1, 2]) - S[j + 1, 1] * (S[j, k + 1] - v_seq[k + 1] * S[j, 2]));
        my(bnd = if(k == 2, 5 * j - 4, 5 * j - 5));
        req(valuation(Dwk, p) >= bnd, Str("Shifted filtration failed p=", p, " j=", j, " k=", k));
        chk++;
      );
    );
  );
  printf("[SCOPE 4/5] GP_SMALL_PRIMES_SHIFTED_FILTRATION checks=%d FAILURES=%d\n", chk, FAILURES);
}

/* [SCOPE 5/5]: Multi-layer direct full-length sum E_{s+1}^{(6)}(1) mod p^{5s} */
F_ps_mod_gp(p, s, k_prec) = {
  my(md = p^k_prec, vp = 0, unit = Mod(1, md), tot = Mod(1, md), inv2 = Mod(1/2, md), lim = p^s - 1, num, den, vn, vd);
  for(r = 1, lim,
    num = 2 * r - 1; vn = valuation(num, p); num /= p^vn;
    den = r; vd = valuation(den, p); den /= p^vd;
    vp += vn - vd;
    unit *= Mod(num, md) / Mod(den, md) * inv2;
    if(6 * vp < k_prec, tot += Mod(p^(6 * vp), md) * unit^6);
  );
  tot;
};
{
  my(plan = [[3, 4, 25], [5, 4, 22], [7, 3, 17], [11, 3, 17], [13, 3, 17], [17, 2, 12], [19, 2, 12], [29, 2, 12], [31, 2, 12]], chk = 0);
  for(i = 1, #plan,
    my(p = plan[i][1], max_s = plan[i][2], pr = plan[i][3], Fs = vector(max_s + 2));
    Fs[1] = Mod(1, p^pr);
    for(s = 1, max_s + 1, Fs[s + 1] = F_ps_mod_gp(p, s, pr));
    req(lift(Fs[2]) % p != 0, "Expected ordinary p");
    for(s = 1, max_s,
      my(Es1 = lift(Fs[s + 2] * Fs[s] - Fs[s + 1]^2));
      req(Es1 == 0 || valuation(Es1, p) >= 5 * s, Str("Multi-layer p^(5s) failed p=", p, " s=", s));
      chk++;
    );
  );
  printf("[SCOPE 5/5] GP_MULTILAYER_FULL_SUM_P5S pairs_checked=%d FAILURES=%d\n", chk, FAILURES);
}

printf("GP_ALL_SCOPES_PASSED FAILURES=%d\n", FAILURES);
quit;
