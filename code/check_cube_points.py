"""Natural candidates fail at points of the raw cube (Definition 3.2, Theorem 2).

For n = 4, 5, 6 and three seeded points of the raw cube each (every raw
entry within 1/100 of the raw centre; the adverse entries are solved so that
the solution of (3.4) is rational, see random_cube_game below):
 (1) the boundary candidate: one row per block at the solution of (3.4);
 (2) the profile of Proposition 6.1 with N = 0..6 (exact every-phase regret,
     and the ratio to 4^-N; Theorem 3: positive and at most 0.3 * 4^-N);
 (3) stationary symmetric profiles (all players quit with hazard p each
     date) for p in {0, 10^-6, 1/100, 2/100, ..., 99/100}: smallest exact
     initial regret over the grid;
 (4) the cube membership of every raw entry that was used.
This shows only that these candidates are not exact equilibria. It is not a
proof of nonexistence (that is Theorem 2) and not a test of the lower bound.
"""
from fractions import Fraction as F
import time

# ---- shared tools (the same in check_upper_bound.py, check_boundary.py and check_cube_points.py)
# Exact (Fraction) tools for the cyclic quitting games of the sector (Definition 3.1, Table 1).
# 
# A game is given by n and a reward function R(i, S) on normalized rewards
# (own solo award subtracted), S a frozenset of quitters (empty = Never).
# A profile is a list of rows; each row is a dict {player: hazard}.
# A profile may have a prefix (played once) followed by a cycle (repeated).
# 
# Everything is exact rational arithmetic.
from fractions import Fraction as F
from itertools import combinations
import math
import random

L = F(25, 6)


def nearest(x, digits):
    """Nearest multiple of 10^-digits (ties upward), as a Fraction."""
    q = F(x) * 10 ** digits
    return F(math.floor(q + F(1, 2)), 10 ** digits)


# ---------------------------------------------------------------- games
class Game:
    """Raw entries near the raw centre (Definition 3.2), normalized on use.

    raw own solo o_i, raw adverse solo a_i (solo quit by i+1),
    raw favorable solo f[i][j] (j not in {i, i+1}), raw designated pair w_i,
    raw other multi-quitter entries (i in S, |S|>=2, S != {i,i+1}),
    raw outsider entries (|S|>=2, i not in S), raw Never d_i.
    Other multi / outsider entries are drawn per (i,S) from a seeded
    generator (deterministic, independent of Python hash randomization).
    """

    def __init__(self, n, own, adverse, fav, pair, never, seed=None,
                 radius=F(1, 100), multi_centre=F(-1), out_centre=F(3, 50)):
        self.n = n
        self.own, self.adverse, self.fav = own, adverse, fav
        self.pair, self.never = pair, never
        self.seed = seed
        self.radius = radius
        self.multi_centre, self.out_centre = multi_centre, out_centre
        self._cache = {}

    def _draw(self, tag, i, S, centre):
        if self.seed is None:
            return centre
        key = (tag, i, S)
        if key not in self._cache:
            rng = random.Random(f"{self.seed}|{tag}|{i}|{sorted(S)}")
            k = rng.randint(-1000, 1000)
            self._cache[key] = centre + self.radius * F(k, 1000)
        return self._cache[key]

    def raw(self, i, S):
        n = self.n
        if not S:
            return self.never[i]
        if len(S) == 1:
            (j,) = tuple(S)
            if j == i:
                return self.own[i]
            if j == (i + 1) % n:
                return self.adverse[i]
            return self.fav[i][j]
        if i in S:
            if len(S) == 2 and (i + 1) % n in S:
                return self.pair[i]
            return self._draw("multi", i, S, self.multi_centre)
        return self._draw("out", i, S, self.out_centre)

    def R(self, i, S):
        return self.raw(i, S) - self.own[i]

    # normalized shorthands
    def m(self, i):
        return -(self.adverse[i] - self.own[i])

    def u(self, i):
        return self.pair[i] - self.own[i]

    def favn(self, i, j):
        return self.fav[i][j] - self.own[i]

    def in_cube(self):
        """Every raw entry within radius of the raw centre."""
        n, r = self.n, self.radius
        ok = True
        for i in range(n):
            ok &= abs(self.own[i]) <= r
            ok &= abs(self.adverse[i] + 1) <= r
            ok &= abs(self.pair[i] - F(1, 4)) <= r
            ok &= abs(self.never[i] + 1) <= r
            for j in range(n):
                if j not in (i, (i + 1) % n):
                    ok &= abs(self.fav[i][j] - L) <= r
        for (tag, i, S), v in self._cache.items():
            c = self.multi_centre if tag == "multi" else self.out_centre
            ok &= abs(v - c) <= r
        return ok


def centre_game(n, pair=F(1, 4), fav_value=L):
    fav = [[fav_value] * n for _ in range(n)]
    return Game(n, [F(0)] * n, [F(-1)] * n, fav, [pair] * n, [F(-1)] * n)


# ---------------------------------------------------------- block maps
def W(game, j, s):
    """W_j of (3.3): rewards of the predecessor j-1 at the n-2 blocks
    following block j (s indexed by the player of the block)."""
    n = game.n
    p = (j - 1) % n
    tot, surv = F(0), F(1)
    for k in range(1, n - 1):
        a = (j + k) % n
        tot += game.favn(p, a) * (1 - s[a]) * surv
        surv *= s[a]
    return tot


def g(game, j, s):
    mm = game.m((j - 1) % game.n)
    return mm / (mm + W(game, j, s))


def float_fixed_point(game, iters=200):
    n = game.n
    s = [0.2] * n
    for _ in range(iters):
        new = []
        for j in range(n):
            p = (j - 1) % n
            mm = float(game.m(p))
            tot, surv = 0.0, 1.0
            for k in range(1, n - 1):
                a = (j + k) % n
                tot += float(game.favn(p, a)) * (1 - s[a]) * surv
                surv *= s[a]
            new.append(mm / (mm + tot))
        s = new
    return s


def solve_adverse_for(game, s):
    """Given rational block survivals s, return the normalized adverse
    losses m_{j-1} that make s the exact solution of the balance equations (3.4)."""
    n = game.n
    return {(j - 1) % n: s[j] * W(game, j, s) / (1 - s[j]) for j in range(n)}


# -------------------------------------------------------------- profiles
def block_rows(actor, mass, N):
    """Rows subdividing one block of total quit mass `mass`, as in Proposition 6.1:
    open with c'=min(mass,4^-N), then c'=min(mass,4c). N=None: one row."""
    if N is None:
        return [{actor: mass}]
    rows, c = [], F(0)
    while c < mass:
        cp = min(mass, 4 * c if c else F(1, 4 ** N))
        rows.append({actor: (cp - c) / (1 - c)})
        c = cp
    return rows


def cycle_profile(n, s, N):
    rows = []
    for j in range(n):
        rows += block_rows(j, 1 - s[j], N)
    return rows


# ---------------------------------------------------------- evaluation
def row_dist(row, exclude=None):
    """Distribution over quitter sets in a row (excluding one player)."""
    actors = [a for a in row if a != exclude and row[a] != 0]
    out = []
    for r in range(len(actors) + 1):
        for S in combinations(actors, r):
            pr = F(1)
            for a in actors:
                pr *= row[a] if a in S else 1 - row[a]
            if pr:
                out.append((frozenset(S), pr))
    return out


class Evaluator:
    def __init__(self, game, cycle, prefix=()):
        self.game, self.cycle, self.prefix = game, list(cycle), list(prefix)
        n = game.n
        rows = self.prefix + self.cycle
        self.rows = rows
        self.ha, self.hb = [], []        # honest absorption reward, survival
        self.q, self.oa, self.ob = [], [], []  # quit value, opp absorption, opp survival
        for row in rows:
            d = row_dist(row)
            self.hb.append(sum((p for S, p in d if not S), F(0)))
            self.ha.append([sum((p * game.R(i, S) for S, p in d if S), F(0)) for i in range(n)])
            qi, oai, obi = [], [], []
            for i in range(n):
                do = row_dist(row, exclude=i)
                qi.append(sum((p * game.R(i, S | {i}) for S, p in do), F(0)))
                oai.append(sum((p * game.R(i, S) for S, p in do if S), F(0)))
                obi.append(sum((p for S, p in do if not S), F(0)))
            self.q.append(qi); self.oa.append(oai); self.ob.append(obi)
        self._values()

    def _values(self):
        n, P, K = self.game.n, len(self.prefix), len(self.cycle)
        V = [[None] * n for _ in range(P + K + 1)]
        for i in range(n):
            a, b = F(0), F(1)        # V_P = a + b V_P over the cycle
            for t in range(P, P + K):
                a += b * self.ha[t][i]
                b *= self.hb[t]
            vP = a / (1 - b) if b != 1 else self.game.R(i, frozenset())
            V[P + K][i] = vP
            for t in range(P + K - 1, -1, -1):
                V[t][i] = self.ha[t][i] + self.hb[t] * V[t + 1][i]
        self.V = V  # V[t] = value before row t; V[P+K] = V[P]

    def nxt(self, t):
        return t + 1

    # one-shot deviations ------------------------------------------------
    def one_shot(self, i, t):
        """(Quit gain, Continue gain) at row t, conditional on reaching it."""
        Vt, Vn = self.V[t][i], self.V[t + 1][i]
        Qg = self.q[t][i] - Vt
        Cg = self.oa[t][i] + self.ob[t][i] * Vn - Vt
        return Qg, Cg

    def initial_one_shot_regret(self, dates):
        n, best, reach = self.game.n, F(0), F(1)
        rows = len(self.rows)
        for t in range(dates):
            tt = t if t < rows else len(self.prefix) + (t - len(self.prefix)) % len(self.cycle)
            for i in range(n):
                Qg, Cg = self.one_shot(i, tt)
                best = max(best, reach * Qg, reach * Cg)
            reach *= self.hb[tt]
        return best

    # full deviations: deviator's stopping problem ------------------------
    def _stop_cycle(self, i, start):
        """Best stopping value for i against the opponents' periodic process
        started at cycle phase `start` (index into cycle): max over quit dates
        in one period and Never (later periods scale the gain over Never by
        the opponents' one-period survival)."""
        P, K = len(self.prefix), len(self.cycle)
        cum, carry, best = F(0), F(1), None
        for k in range(K):
            t = P + (start + k) % K
            v = cum + carry * self.q[t][i]
            best = v if best is None or v > best else best
            cum += carry * self.oa[t][i]
            carry *= self.ob[t][i]
        never = cum / (1 - carry) if carry != 1 else self.game.R(i, frozenset())
        return max(best, never)

    def phase_regret(self, start):
        """Regret starting at cycle phase `start` (no prefix)."""
        P = len(self.prefix)
        n = self.game.n
        return max(self._stop_cycle(i, start) - self.V[P + start][i] for i in range(n))

    def initial_regret(self):
        n, P = self.game.n, len(self.prefix)
        out = F(0)
        gains = []
        for i in range(n):
            cum, carry, best = F(0), F(1), None
            for t in range(P):
                v = cum + carry * self.q[t][i]
                best = v if best is None or v > best else best
                cum += carry * self.oa[t][i]
                carry *= self.ob[t][i]
            v = cum + carry * self._stop_cycle(i, 0)
            best = v if best is None or v > best else best
            gains.append(best - self.V[0][i])
        return max(gains), gains

    def every_phase_regret(self):
        return max(self.phase_regret(p) for p in range(len(self.cycle)))


# ------------------------------------------------- random games of the cube
def random_cube_game(n, seed, zero_pair=False, digits=6):
    """A game of the raw cube (radius 1/100) with a RATIONAL solution of (3.4).

    All raw entries are drawn from a seeded generator, except the raw adverse
    entries, which are then solved so that a rational s (the float fixed point
    taken to the nearest multiple of 10^-digits) is the exact solution. The solved adverse
    entries are checked to stay inside the cube. zero_pair=True sets the raw
    designated pair equal to the raw own solo (u_i = 0, the boundary); such a
    game is in the sector (Table 1) but not in the raw cube.
    """
    rng = random.Random(f"cube|{n}|{seed}|{zero_pair}")
    r = lambda c, rad=F(1, 100): c + rad * F(rng.randint(-1000, 1000), 1000)
    own = [r(F(0), F(1, 200)) for _ in range(n)]
    fav = [[r(L) for _ in range(n)] for _ in range(n)]
    never = [r(F(-1)) for _ in range(n)]
    pair = [own[i] if zero_pair else r(F(1, 4)) for i in range(n)]
    target_adv = [r(F(-1), F(1, 200)) for _ in range(n)]
    game = Game(n, own, target_adv, fav, pair, never, seed=f"{n}|{seed}")
    sf = float_fixed_point(game)
    s = [nearest(x, digits) for x in sf]
    m = solve_adverse_for(game, s)
    game.adverse = [own[i] - m[i] for i in range(n)]
    for j in range(n):
        assert g(game, j, s) == s[j]
    return game, s


def in_sector(game):
    """Normalized entries of the single-quitter and pair outcomes within
    the sector (Table 1) (multi-quitter entries are checked lazily via in_cube)."""
    n, ok = game.n, True
    for i in range(n):
        ok &= F(49, 50) <= game.m(i) <= F(51, 50)
        ok &= F(0) <= game.u(i) <= F(3, 10)
        for j in range(n):
            if j not in (i, (i + 1) % n):
                ok &= abs(game.favn(i, j) - L) <= F(1, 50)
    return ok
# ---- end of the shared tools


def run(n, seed):
    game, s = random_cube_game(n, seed)
    print(f"-- n={n}, cube point seed {seed}: u = " +
          ", ".join(f"{float(game.u(i)):.4f}" for i in range(n)) +
          "; s = " + ", ".join(f"{float(x):.6f}" for x in s))
    ok = in_sector(game)
    r1 = Evaluator(game, cycle_profile(n, s, None)).every_phase_regret()
    print(f"   (1) one-row block cycle: every-phase regret {float(r1):.6f}")
    ok &= r1 > 0
    line = []
    for N in range(7):
        r = Evaluator(game, cycle_profile(n, s, N)).every_phase_regret()
        ok &= 0 < r <= F(3, 10) / 4 ** N
        line.append(f"{float(r * 4**N):.6f}")
    print(f"   (2) Proposition 6.1 profile, every-phase regret * 4^N, N=0..6: " + ", ".join(line))
    grid = [F(0), F(1, 10 ** 6)] + [F(k, 100) for k in range(1, 100)]
    best = None
    for p in grid:
        r, _ = Evaluator(game, [{i: p for i in range(n)}]).initial_regret()
        if best is None or r < best[1]:
            best = (p, r)
    print(f"   (3) stationary symmetric: smallest initial regret {float(best[1]):.6f} at p={best[0]}")
    ok &= best[1] > 0
    cube = game.in_cube()
    print(f"   (4) all used raw entries inside the cube: {cube}")
    ok &= cube
    print(f"   all as stated: {ok}")
    return ok


if __name__ == "__main__":
    t0 = time.time()
    allok = True
    for n in (4, 5, 6):
        for seed in (11, 12, 13):
            allok &= run(n, seed)
    print(f"ALL CUBE-POINT CHECKS PASS: {allok}")
    print(f"run time {time.time()-t0:.1f} s")
