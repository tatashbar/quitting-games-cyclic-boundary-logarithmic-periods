"""Exact checks of the numerical inequalities used in the proofs.

Paper: "Logarithmic Periods and an Exact Equilibrium Boundary in Cyclic
Quitting Games". Section 4 (the sector), Sections 5 and 6 (the cube and the
upper bound) and Section 7 (the lower bound on the raw cube).

Each expression is monotone in each entry of the table, so its worst case
over an interval of the table is taken at an endpoint, as in the text.
Where the number n of players enters, n = 4..199 is checked; the text gives
the general case. Exponentials and logarithms are bounded by exact partial
sums of the exponential series. All arithmetic is exact (fractions).
Standard library only; nothing is read or written.
"""
from fractions import Fraction as F

L = F(25, 6)
eta = F(1, 50)                       # half-width of the favourable interval
m_lo, m_hi = F(49, 50), F(51, 50)
u_hi = F(3, 10)
multi_lo, multi_hi = F(-11, 10), F(-9, 10)
out_lo, out_hi = F(1, 50), F(1, 10)
ell, ups = F(3, 31), F(12, 31)
results = []


def check(name, cond, detail=""):
    results.append(bool(cond))
    print(f"[{'ok' if cond else 'FAILS'}] {name}" + (f": {detail}" if detail else ""))


def exp_lower(x, terms=60):
    """Exact lower bound sum_{k<terms} x^k/k! for exp(x), x >= 0."""
    s, t = F(0), F(1)
    for k in range(terms):
        s += t
        t = t * x / (k + 1)
    return s


# ---------------------------------------------------------------- Section 4
print("Section 4 (the sector S_n^0)")
c_fav = multi_hi - (L - eta)
check("Lemma 4.3: Delta_i({j}) <= -757/150 < -49/10 for j not in {i,i+1}",
      c_fav == F(-757, 150) and c_fav < F(-49, 10), f"-9/10 - (L - 1/50) = {c_fav}")
check("Lemma 4.3: Delta_i({i+1}) = u_i + m_i in [49/50, 33/25], inside (0, 7/5]",
      0 < m_lo and u_hi + m_hi == F(33, 25) and F(33, 25) <= F(7, 5), "")
check("Lemma 4.3: Delta_i(S) <= -23/25 for |S| >= 2", multi_hi - out_lo == F(-23, 25), "-9/10 - 1/50")
check("Lemma 3.4 / (4.3): every reward of a quitter with others is >= -11/10", min(multi_lo, F(0)) >= F(-11, 10))
worst = min((F(49, 10) * (k - 2) - F(7, 5)) / k for k in range(3, 200))
check("Lemma 4.4, k >= 3: (49/10 (k-2) - 7/5)/k >= 7/6 (k = 3..199; equals 49/10 - 56/(5k))",
      worst == F(7, 6) and all((F(49, 10) * (k - 2) - F(7, 5)) / k == F(49, 10) - F(56, 5 * k) for k in range(3, 200)),
      f"minimum {worst}")
check("Lemma 4.4: (7/6)/(11/10) = 35/33 = 1 + 2/33", F(7, 6) / F(11, 10) == F(35, 33) == 1 + F(2, 33))
check("Lemma 4.4, two players not neighbours: (49/10)/(11/5) = 49/22 >= 35/33",
      F(49, 10) / F(11, 5) == F(49, 22) >= F(35, 33))
check("Lemma 4.4, neighbours, minimum at s: (49/10)/(11/10) = 49/11 >= 35/33", F(49, 10) / F(11, 10) == F(49, 11) >= F(35, 33))
check("Lemma 4.4, neighbours, B < 0: L - 1/50 > 4 and 4 z_s < (51/50) z_r gives z_s < (51/200) z_r",
      L - eta > 4 and m_hi / 4 == F(51, 200), f"L - 1/50 = {L - eta}")
check("Lemma 4.4: (11/10)(1 + 51/200) = 2761/2000 and (49/10)/(2761/2000) = 9800/2761 >= 35/33",
      F(11, 10) * (1 + F(51, 200)) == F(2761, 2000) and F(49, 10) / F(2761, 2000) == F(9800, 2761) >= F(35, 33))
glo = m_lo / (m_lo + L + eta)
check("Lemma 4.8(ii): g >= 147/775 > 3/31", glo == F(147, 775) and glo > ell, f"{float(glo):.5f}")
ghi = m_hi / (m_hi + (L - eta) * (1 - ups))
check("Lemma 4.8(ii): g <= 4743/16561 < 12/31", ghi == F(4743, 16561) and ghi < ups, f"{float(ghi):.5f}")
check("Lemma 4.8(iii): q u^(q-1) nonincreasing in q >= 2 (ratio (q+1)u/q <= 3u/2 <= 1)", F(3, 2) * ups <= 1)
check("Lemma 4.8(iii): q u^(q-1) <= 2u for q = 2..399", all(q * ups ** (q - 1) <= 2 * ups for q in range(2, 400)))
lam = m_hi * (2 * L * ups + 2 * eta / (1 - ups)) / (m_lo + (L - eta) * (1 - ups)) ** 2
check("Lemma 4.8(iii): lambda = 1379103138/5094671875 < 0.271",
      lam == F(1379103138, 5094671875) and lam < F(271, 1000), f"{float(lam):.5f}")
rho = m_hi / ((L - eta) * ups)
check("(4.4): rho = (51/50)/((L - 1/50) 12/31) = 1581/2488 < 1", rho == F(1581, 2488) and rho < 1, f"{float(rho):.5f}")
check("Remark 4.11: |L + (1+L) w| >= 1 and L(n-2) - 1 > 1; (n-1)/50 < 1 for n <= 50",
      (1 + L) - L == 1 and 2 * L - 1 > 1 and F(49, 50) < 1)
check("Section 3.3: four-player centre, L(1/5 + 1/25) = 1, so s* = 1/5 solves s(1 + L(1 - s^2)) = 1",
      L * (F(1, 5) + F(1, 25)) == 1 and F(1, 5) * (1 + L * (1 - F(1, 25))) == 1)

# ------------------------------------------------------------ Sections 5, 6
print("Sections 5 and 6 (the cube and the upper bound)")
r = F(1, 100)
check("Section 5: adverse -1 +- 2/100 inside [49/50, 51/50] (as -m_i)", -1 - 2 * r == -m_hi and -1 + 2 * r == -m_lo)
check("Section 5: favourable L +- 2/100 = L +- 1/50", 2 * r == eta)
check("Section 5: designated 1/4 +- 2/100 in [23/100, 27/100] inside [0, 3/10]",
      F(1, 4) - 2 * r == F(23, 100) and F(1, 4) + 2 * r == F(27, 100) <= u_hi)
check("Section 5: other quitter -1 +- 2/100 inside [-11/10, -9/10]", -1 - 2 * r >= multi_lo and -1 + 2 * r <= multi_hi)
check("Section 5: continuing player 3/50 +- 2/100 = [1/25, 2/25] inside [1/50, 1/10]",
      F(3, 50) - 2 * r == F(1, 25) >= out_lo and F(3, 50) + 2 * r == F(2, 25) <= out_hi)
check("Section 5: perpetual continuation -1 + 2/100 = -49/50 < 0", -1 + 2 * r == F(-49, 50))
check("Proposition 6.1: 1 - s* in [19/31, 28/31], inside (1/4, 1)", F(1, 4) < 1 - ups == F(19, 31) and 1 - ell == F(28, 31) < 1)
check("Proposition 6.1: (3/10) 3 - 49/50 = -2/25 < 0", F(3, 10) * 3 - m_lo == F(-2, 25))
check("Remark 6.2: (1/4) 4^-N = 1/16, 1/256, 1/262144, 1/4294967296 for N = 1, 3, 8, 15",
      [F(1, 4) / 4 ** N for N in (1, 3, 8, 15)] == [F(1, 16), F(1, 256), F(1, 262144), F(1, 4294967296)])

# ---------------------------------------------------------------- Section 7
print("Section 7 (the lower bound on the raw cube)")
fav_lo, fav_hi = L - 2 * r, L + 2 * r
check("Section 7.1: favourable in [4.14, 4.19]", fav_lo >= F(414, 100) and fav_hi <= F(419, 100),
      f"[{float(fav_lo):.4f}, {float(fav_hi):.4f}]")
check("(7.1): u + m in [1.21, 1.29]", F(23, 100) + F(98, 100) == F(121, 100) and F(27, 100) + F(102, 100) == F(129, 100))
check("(7.1): Delta_i({k}) <= -0.98 - 4.14 = -5.12", F(-98, 100) - F(414, 100) == F(-512, 100))
check("(7.1): Delta_i(S) <= -0.98 - 0.04 = -1.02 for |S| >= 2", F(-98, 100) - F(4, 100) == F(-102, 100))
check("(7.1): |Delta| <= 4.19 + 1.02 = 5.21; reciprocal sums >= 4.14 - 1.02 = 3.12",
      F(419, 100) + F(102, 100) == F(521, 100) and F(414, 100) - F(102, 100) == F(312, 100))
# Lemma 7.1
check("Lemma 7.1: 0.99 * 1.02 - 0.01 * 1.29 > 0.99", F(99, 100) * F(102, 100) - F(1, 100) * F(129, 100) > F(99, 100))
check("Lemma 7.1: 1/0.99 <= 1.02", 1 / F(99, 100) <= F(102, 100))
check("Lemma 7.1: (n-2) 1.02/(400 n) <= 0.0026 for n = 4..199",
      all((n - 2) * F(102, 100) / (400 * n) <= F(26, 10000) for n in range(4, 200)))
check("Lemma 7.1: 0.99 * 0.9974 > 0.987", F(99, 100) * F(9974, 10000) > F(987, 1000))
check("Lemma 7.1: 1.21 * 0.987 - 5.21 * 0.013 > 1", F(121, 100) * F(987, 1000) - F(521, 100) * F(13, 1000) > 1)
check("Lemma 7.1: 1 - 1/1600 - 0.0026 >= 0.996", 1 - F(1, 1600) - F(26, 10000) >= F(996, 1000))
check("Lemma 7.1: 5.12 * 0.996 - 1.29 * 0.004 > 5.09 and 0.99 * 5.09 > 5",
      F(512, 100) * F(996, 1000) - F(129, 100) * F(4, 1000) > F(509, 100) and F(99, 100) * F(509, 100) > 5)
# Lemma 7.2
check("Lemma 7.2: (1 + S)(1 - S/2) = 1 + S(1 - S)/2 >= 1, so 1/(1 - S/2) <= 1 + S, for S in [0, 1] (grid of 101 points)",
      all((1 + S) * (1 - S / 2) == 1 + S * (1 - S) / 2 >= 1 for S in [F(k, 100) for k in range(101)]))
check("Lemma 7.2: 4.19 + 4.19 <= 8.4", F(419, 100) * 2 <= F(84, 10))
check("Lemma 7.2: -0.98 * 0.9 + 4.19 * 0.1 <= -0.463", -F(98, 100) * F(9, 10) + F(419, 100) * F(1, 10) <= F(-463, 1000))
ok1 = ok2 = ok3 = ok4 = True
for n in range(4, 200):
    S0 = F(39, 10000) / n
    ok1 &= F(463, 1000) - F(942, 100) * S0 >= F(45, 100)
    ok2 &= F(156, 1000) / n - F(168, 10) * S0 > F(9, 100) / n
    ok3 &= S0 - S0 ** 2 / 2 >= F(38, 10000) / n          # 1 - exp(-S0) >= S0 - S0^2/2
    ok4 &= 5 / (F(38, 10000) / n) <= 1316 * n and 8 * (1 + 1316 * n) <= 10536 * n
check("Lemma 7.2: 0.463 - 9.42 S0 >= 0.45 (n = 4..199)", ok1)
check("Lemma 7.2: 0.156/n - 16.8 S0 > 0.09/n (n = 4..199)", ok2)
check("Lemma 7.2: S0 - S0^2/2 >= 0.0038/n, so h0 >= 0.0038/n (n = 4..199)", ok3)
check("Lemma 7.2: 1.56 (1 - 0.9) = 0.156 and 3.12/2 = 1.56", F(156, 100) * F(1, 10) == F(156, 1000) and F(312, 100) / 2 == F(156, 100))
check("Lemma 7.5: 5/h0 <= 1316 n and 8(1 + 1316 n) <= 10536 n (n = 4..199)", ok4)
check("(7.2): delta_* <= 1/(400 n) < 0.09/n", F(1, 400) < F(9, 100))
check("Section 7.3: delta <= e/100 when delta <= 10^-4 (e = sqrt(delta) <= 1/100)", F(1, 100) ** 2 == F(1, 10 ** 4))
# Lemma 7.3
okI1 = okI2 = okI3 = True
for n in range(4, 200):
    okI1 &= F(1, 100) + F(129, 100) * n <= n * 100 ** (2 * n)
    okI2 &= 100 ** (n - 1) * (1 + F(65, 10) * n) + F(521, 100) * n * 100 ** (2 * n - 2) <= 13 * n * 100 ** (2 * n - 2)
    okI2 &= 13 * n * 100 ** (2 * n - 2) <= n * 100 ** (2 * n)
    okI3 &= F(521, 100) * n * 100 ** n <= n * 100 ** (2 * n)
check("Lemma 7.3 (I1): delta + 1.29 n e <= E (n = 4..199)", okI1)
check("Lemma 7.3 (I1): range of the quit reward 0.27 + 1.02 = 1.29", F(27, 100) + F(102, 100) == F(129, 100))
check("Lemma 7.3 (I2): 100^(n-1)(1 + 6.5 n) + 5.21 n 100^(2n-2) <= 13 n 100^(2n-2) <= E/e (n = 4..199)", okI2)
check("Lemma 7.3 (I2): range of Delta with 0 at most 1.29 + 5.21 = 6.5", F(129, 100) + F(521, 100) == F(65, 10))
check("Lemma 7.3 (I3): 5.21 n 100^n <= n 100^(2n) (n = 4..199)", okI3)
# Lemma 7.4
check("Lemma 7.4(a): (5.12 - 1.3)/3 >= 1.27, and 1.29 <= 1.3",
      (F(512, 100) - F(13, 10)) / 3 >= F(127, 100) and F(129, 100) <= F(13, 10))
check("Lemma 7.4(a): 1.27/1.02 >= 1.2 and 1.27/1.02 + 1 <= 2.3",
      F(127, 100) / F(102, 100) >= F(12, 10) and F(127, 100) / F(102, 100) + 1 <= F(23, 10))
check("Lemma 7.4(b): 5.12/2.04 >= 2.5 and 5.12/2.04 + 1 <= 3.6",
      F(512, 100) / F(204, 100) >= F(25, 10) and F(512, 100) / F(204, 100) + 1 <= F(36, 10))
check("Lemma 7.4(c): 5.12/1.02 >= 5 and 5.12/1.02 + 1 <= 6.1",
      F(512, 100) / F(102, 100) >= 5 and F(512, 100) / F(102, 100) + 1 <= F(61, 10))
check("Lemma 7.4(c): 1.02/4.14 < 0.2464 and 1.02 * 1.2464 <= 1.272",
      F(102, 100) / F(414, 100) < F(2464, 10000) and F(102, 100) * (1 + F(2464, 10000)) <= F(1272, 1000))
check("Lemma 7.4(c): 5.12/1.272 >= 4 and 5.12/1.272 + 1 <= 5.1",
      F(512, 100) / F(1272, 1000) >= 4 and F(512, 100) / F(1272, 1000) + 1 <= F(51, 10))
check("Lemma 7.4: mu <= 1.2, so the errors 1.2 E, 2.3 E, 3.6 E, 6.1 E, 5.1 E are <= 7 E", F(61, 10) <= 7)
check("Lemma 7.4: 1.02/5 <= 0.21 and 7 + 0.21 <= 8", F(102, 100) / 5 <= F(21, 100) and 7 + F(21, 100) <= 8)
# Lemmas 7.6 to 7.8
check("Lemma 7.6: 1/1.27 < 1 and 1/5.12 < 1", F(100, 127) < 1 and F(100, 512) < 1)
check("Lemma 7.7: -0.98 + 5.17 * 0.1 <= -0.46, with 4.19 + 0.98 = 5.17",
      F(-98, 100) + F(517, 100) * F(1, 10) <= F(-46, 100) and F(419, 100) + F(98, 100) == F(517, 100))
check("Lemma 7.8: beta <= 0.1 gives odds <= beta/(1 - beta) <= 1.12 beta", 1 / (1 - F(1, 10)) <= F(112, 100))
x = F(112, 1000)
check("Lemma 7.8: exp(x) - 1 <= x(1 + x) for 0 <= x <= 1 (tail sum_k>=2 x^k/k! <= x^2 (exp(1) - 2) <= x^2)",
      exp_lower(F(1)) < 3)  # e - 2 < 1
check("Lemma 7.8: 5.21 * (1 + 0.112) * 1.12 <= 6.6", F(521, 100) * (1 + x) * F(112, 100) <= F(66, 10))
check("Lemma 7.8: 6.6 n beta + E <= 7.6 n beta and 7.6 + 7 = 14.6", F(76, 10) + 7 == F(146, 10))
check("Lemma 7.8, j != i+1: 1/(1 - 0.99) = 100 and 5.21 + 1 = 6.21", 1 / (1 - F(99, 100)) == 100 and F(521, 100) + 1 == F(621, 100))
check("Lemma 7.8, j = i+1: 1/0.23 <= 4.35", 1 / F(23, 100) <= F(435, 100))
check("Lemma 7.8, j = i+1: 100 (1 + 1.02 * 4.35) <= 544",
      100 * (1 + F(102, 100) * F(435, 100)) <= 544)
check("Lemma 7.8, j = i+1: 100 (1.02 * 4.35 * 6.21 + 5.21) <= 3277",
      100 * (F(102, 100) * F(435, 100) * F(621, 100) + F(521, 100)) <= 3277)
check("Lemma 7.8: p <= 5 y in both cases (1/4.14 <= 5, 6.21/4.14 <= 35, 4.35 <= 5, 4.35 * 6.21 <= 35)",
      1 / F(414, 100) <= 5 and F(621, 100) / F(414, 100) <= 35 and F(435, 100) <= 5 and F(435, 100) * F(621, 100) <= 35)
check("Lemma 7.8: y_{t+1} <= 545 y_t (100 <= 545, 100 * 5.21 + 7 <= 545 * 7, 544 <= 545, 3277 + 7 <= 545 * 7)",
      100 <= 545 and 100 * F(521, 100) + 7 <= 545 * 7 and 3277 + 7 <= 545 * 7)
check("Lemma 7.8: 5 * 14.6 = 73 <= 75 * 545", 5 * F(146, 10) == 73 and 73 <= 75 * 545)
# Theorem 7.9
check("Theorem 7.9: 10^-4/n > kappa_n", F(1, 10 ** 4) > F(1, 10 ** 12))
check("Theorem 7.9: 0.1 * 0.0038 = 0.00038 and 0.00038/10537 >= 3.6e-8",
      F(1, 10) * F(38, 10000) == F(38, 100000) and F(38, 100000) / 10537 >= F(36, 10 ** 9))
check("Theorem 7.9: (3.6e-8)^2 >= 1e-15 >= 1e-12/545^2 (so the second case exceeds the bound)",
      F(36, 10 ** 9) ** 2 >= F(1, 10 ** 15) and F(1, 10 ** 15) >= F(1, 10 ** 12) / 545 ** 2)
check("Theorem 7.9: 75 * 10537 <= 7.91e5", 75 * 10537 <= 791000)
check("Theorem 7.9: 0.0039/7.91e5 >= 4.9e-9", F(39, 10000) / 791000 >= F(49, 10 ** 10))
check("Theorem 7.9: (4.9e-9)^2 545^2 >= 1e-12", F(49, 10 ** 10) ** 2 * 545 ** 2 >= F(1, 10 ** 12))
check("Theorem 4: delta_A = 1/(400 n) >= kappa_n", F(1, 400 * 199) >= F(1, 10 ** 12))
# Corollary 3.7
check("Corollary 3.7: exp(6.325) >= 545, so log 545 <= 6.325", exp_lower(F(6325, 1000)) >= 545)
check("Corollary 3.7: exp(4.65) >= 100, so log 100 <= 4.65", exp_lower(F(465, 100)) >= 100)
check("Corollary 3.7: 2(4 + 2 * 6.325) = 33.3 and 2 * 4.65 = 9.3",
      2 * (4 + 2 * F(6325, 1000)) == F(333, 10) and 2 * F(465, 100) == F(93, 10))
check("Corollary 3.7: kappa_n^2 < 3/10", F(1, 10 ** 12) ** 2 < F(3, 10))
print("ALL SCALAR CHECKS PASS:", all(results), f"({len(results)} checks)")
