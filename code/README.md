# Programs for the paper on logarithmic periods and an exact equilibrium boundary in cyclic quitting games

This folder contains the programs for the finite computations behind the paper "Logarithmic Periods and an Exact
Equilibrium Boundary in Cyclic Quitting Games". The theorems rest on the written proofs; the programs compute
examples in chosen games and check the numerical constants of the proofs. The output of each program, as printed
by the command given below, is in the subfolder `outputs`, in the file `outputs/<name>.txt`; the first line of
each output file is the command.

Section and statement numbers below are those of the paper: Definition 3.1 and Table 1 (the sector), Definition
3.2 (the raw cube), the balance equations (3.4), Theorem 1 (the exact boundary), Theorem 2 (no exact equilibrium
on the cube), Theorem 3 (logarithmic periods suffice), Theorem 4 (logarithmic periods are needed), Corollary 3.7
(the order of the least period), Lemmas 4.3, 4.4 and 4.8, Proposition 6.1 (geometric subdivision), Remark 6.2
(the four-player centre), Lemmas 7.1 to 7.8 and Theorem 7.9 (the lower bound).

## Requirements and how to run

- Python 3.11.0 was used (any Python 3.8 or later should do); standard library only.
- Run every command from this folder. No program reads the network, reads or writes a file, or starts another
  process; everything is printed to the screen. Each program is self-contained. The programs
  `check_upper_bound.py`, `check_boundary.py` and `check_cube_points.py` contain the same block of shared tools
  (games, block profiles, exact values, the deviator's stopping problem).
- The arithmetic is exact (`fractions.Fraction`), and every test is an exact comparison. Decimal numbers in the
  outputs are rounded and serve only for display. The seeded games are drawn from Python's `random` module with
  fixed string seeds, so the output is the same at every run.
- Against a periodic profile, the gain of quitting at a date k periods later than a date t, measured against
  never quitting, is the gain at t multiplied by the k-th power of the opponents' survival over one period. So
  the best deviation is a quit date within one period or never quitting, and the programs compare exactly these.
- In the outputs a "row" is a date of the period.
- The times below are those of one core of a personal computer, measured for the saved outputs. Three programs
  print their own run time on the last line; it varies from run to run.

## check_scalars.py (Sections 4 to 7)

Checks every numerical inequality used in the proofs, at the endpoints of the intervals of the table, where each
expression is monotone in each entry: the coefficients of Lemma 4.3 (-757/150, [49/50, 33/25], -23/25); the
ratios of Lemma 4.4 (7/6, 35/33, 49/22, 49/11, 2761/2000, 9800/2761); the constants of Lemma 4.8 (147/775 > 3/31,
4743/16561 < 12/31, lambda = 1379103138/5094671875 < 0.271) and the ratio 1581/2488 of (4.4); the guard
(3/10)3 < 49/50 of Proposition 6.1; the normalized intervals of the raw cube (Section 5); and every constant of
Lemmas 7.1 to 7.8, Theorem 7.9, Theorem 4 and Corollary 3.7. Where the number n of players enters, n = 4 to 199 is
checked; the proofs give the general case. Exponentials and logarithms are bounded by exact partial sums of the
exponential series (log 545 <= 6.325, log 100 <= 4.65). It prints one line per check and the number of checks
(86). Command: `python3 check_scalars.py`. Run time: 0.8 s.

## check_four_player_example.py (Remark 6.2, Proposition 6.1, Theorem 1(b))

The four-player centre of the raw cube, normalized: adverse solo reward -1, favourable solo reward 25/6,
designated reward 1/4, other quitter rewards -1, reward 3/50 of a player who continues while two or more quit,
and -1 for perpetual continuation; the block survival is 1/5. For N = 1, 3, 8, 15 it builds the profile of
Proposition 6.1 and asserts that it has 4(N+1) dates per period and regret exactly 4^-(N+1) at every phase
(1/16, 1/256, 1/262144, 1/4294967296 in 8, 16, 36, 64 dates). With designated reward 0 it asserts that the cycle
of four dates has regret 0 at every phase. At the top it asserts the bounds of Lemma 4.8 (box and contraction
bound below 1/3), 35/33 and L(1/5 + 1/25) = 1. Command: `python3 check_four_player_example.py`. Run time: 2.6 s.

## check_boundary.py (Theorem 1(b) and (c))

Designated rewards 0, n = 4, 5, 6: the four-player centre; for n = 5 and 6 the symmetric game whose favourable
solo reward is chosen within 1/100 of 25/6 so that the solution of (3.4) is 39/200, respectively 97/500; and two
seeded games of the sector for each n, whose adverse solo rewards are chosen so that the solution of (3.4) is
rational. For the cycle with one date per block it checks: every active player is indifferent between quitting
and continuing; all values are nonnegative; each player has value 0 at its own block and at the next block; the
regret is 0 at every phase. It checks regret 0 when the blocks are cut into dates as in Proposition 6.1 with
N = 2 and when an idle date is inserted after every block. It checks the first-block condition: a first block
with survival s*_0 + d, followed by the periodic cycle from the next player, has initial regret 0 for
d = 0, 1/10000, 1/100 and positive regret for d = -1/10000, -1/100. Changing the survival of one later block once,
by +-1/1000, gives positive regret, as Theorem 1(c) requires. With designated rewards 1/4 the same cycle has
positive regret. Command: `python3 check_boundary.py`. Run time: 2.2 s.

## check_upper_bound.py (Proposition 6.1, Theorem 3)

Builds the profile of Proposition 6.1 for N = 0 to 10 in three kinds of symmetric games with designated reward
1/4: the four-player centre (solution 1/5); for n = 5 and 6 the games of the cube with favourable solo reward
8000000/1923519 and 62500000000/15022115781 (solutions 39/200 and 97/500); and, for N <= 6, the centres for
n = 5 and 6, whose solution of (3.4) is irrational and is replaced by a rational number within 10^-40. For each
N it prints the number of dates of a period, the exact initial regret, the largest gain of a single quit or
continuation weighted by the probability of reaching its date (first n(N+1) dates), and the exact every-phase
regret, each multiplied by 4^N. Result: exactly n(N+1) dates; every-phase regret exactly (1/4)4^-N for N >= 1 in
the first two kinds of games (161/800 and 403/2000 for N = 0, n = 5, 6); at the centres for n = 5, 6 the product
differs from 1/4 by less than 10^-36 for 1 <= N <= 6. Command: `python3 check_upper_bound.py`. Run time: 10.8 s.

## check_cube_points.py (Theorems 2 and 3)

Nine seeded games of the raw cube, three for each of n = 4, 5, 6; every payoff that is used is checked to lie
within 1/100 of the raw centre, and the adverse solo rewards are chosen so that the solution of (3.4) is
rational. For each game it computes the every-phase regret of the cycle with one date per block (0.202 to
0.212), of the profiles of Proposition 6.1 for N = 0 to 6 (positive and at most (3/10)4^-N; multiplied by 4^N it
equals the largest designated reward for N >= 1), and the least initial regret of the stationary symmetric
profiles with quit probability p in {0, 10^-6, 1/100, 2/100, ..., 99/100} (0.52 to 0.61). All are positive. This
illustrates Theorem 2 for these candidates; it is not a proof of nonexistence. Command:
`python3 check_cube_points.py`. Run time: 19 s.

## What the programs do not show

Theorem 1(a) and (c), Theorem 2, Theorem 4 and Corollary 3.7 rest on the written proofs only: no finite
computation can exclude all profiles, and the programs evaluate finitely many profiles in finitely many games.
Games of the sector with an irrational solution of (3.4), other than the two centres, and numbers of players
above six are not computed. The constants of the proofs are checked by `check_scalars.py`; the steps of the
proofs that use them are not checked by a program.
