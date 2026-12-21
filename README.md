# Logarithmic Periods and an Exact Equilibrium Boundary in Cyclic Quitting Games

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25107858 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25107859 .

## What this is

A paper (`paper/logboundary.pdf`, with its LaTeX source `paper/logboundary.tex`) and the programs that compute its
examples and check its numerical constants, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: Python programs and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## Summary

The paper studies undiscounted quitting games with n >= 4 players placed on a directed cycle, with rewards measured
from each player's reward for quitting alone. When player i+1 quits alone, player i receives about -1; when any
other player quits alone, player i receives about 25/6; when i quits together with i+1 and nobody else, i receives
a designated reward u_i in [0, 3/10]; a quitter in any other set of two or more quitters receives about -1, and a
player who continues while two or more others quit receives a small positive reward. Each reward varies
independently in an interval (the sector). Strategies are independent, and deviations are unrestricted.

1. The exact boundary (Theorem 1). If some player prefers quitting alone to perpetual continuation, an exact Nash
   equilibrium exists if and only if all designated rewards vanish. On that boundary all exact equilibria are
   described: one player acts at a time, in the cyclic order; every block of dates after the first has the
   survival probability given by the unique solution of n balance equations, whose map is a contraction; the
   first block may carry less quit mass, not more. This holds among all profiles, periodic or not, and every such
   profile has regret zero at every date.
2. No exact equilibrium on a cube (Theorem 2). No game within 1/100 of an explicit table, in all n 2^n payoffs,
   has an exact equilibrium.
3. Logarithmic periods suffice (Theorem 3). For every table of the sector and every N >= 0, a periodic profile of
   period n(N+1), with one active player at each date, has regret at most (3/10)4^(-N) at every phase.
4. Logarithmic periods are needed (Theorem 4). On the cube, every profile that is periodic from the first date
   with period K has initial regret at least kappa_n K^-4 (545^2 100^n)^-K, with kappa_n = 10^-12 n^-10 10^-8n.
   So the least period for regret epsilon lies between log(1/epsilon)/(33.3 + 9.3n) and
   n(ceil(log_4(3/(10 epsilon))) + 1) for epsilon <= kappa_n^2 (Corollary 3.7).

## What is not claimed

The results concern the sector and the cube; no other game is classified, and the intervals are not claimed to
be the largest possible. The lower bound is proved on the cube only, for profiles that are periodic from the first
date; it says nothing about profiles that are periodic only later or not periodic, and its constants are crude.
The equilibria excluded are exact and in independent strategies; correlated strategies and public signals are not
covered. The programs check examples and constants, not the theorems. The results have not yet been peer
reviewed.

## Relation to earlier work

Results of the same kind for another class of games (the forked class) are in Part 5 of a series on quitting
games: no exact equilibrium on an open set, a lower bound of order log(1/epsilon) on the period of every periodic
profile with initial regret epsilon, and an exact equilibrium if and only if certain pair rewards vanish. The
method of the growing loss is that of Part 1 and Part 5, and the lower bound follows the scheme of Part 5. The
profiles of Theorem 3 are the balanced block profiles with geometric subdivision of Part 2, with n blocks. For four
players and vanishing designated rewards, a periodic exact equilibrium follows from Theorem 1 of Part 8. A note of
E. Gershuni (repository elazarg/UniformEquilibrium, 23 October 2026, commit 5ecc8b8) states the existence of
approximate (uniform) equilibria for every four-player table with the sign pattern of the sector; another note
(18 November 2026, commit cead5ed) states, for a different four-player table and tables near it, the absence of
exact equilibrium and a bound of order log(1/epsilon) on periods. The proofs of these notes were not verified
here, and the paper does not depend on them. What the paper adds is listed in its Sections 1 and 2.

## How to run

The programs need Python 3.8 or later and use only the standard library. `code/README.md` gives the command of
each program, what it checks and its run time. Run every command from the folder `code/`:

- `python3 check_scalars.py` checks every numerical inequality used in the proofs, in exact arithmetic.
- `python3 check_four_player_example.py` computes the profiles of Proposition 6.1 at the four-player centre for
  N = 1, 3, 8, 15 (regret 4^-(N+1)) and the exact cycle with designated reward 0.
- `python3 check_boundary.py` checks the exact equilibria of Theorem 1(b) and the first-block condition in nine
  boundary games with n = 4, 5, 6.
- `python3 check_upper_bound.py` computes the regret of the profiles of Proposition 6.1 for N = 0 to 10 and
  n = 4, 5, 6.
- `python3 check_cube_points.py` computes the regret of natural candidate profiles at nine points of the cube.

All arithmetic is exact (Python fractions). The saved outputs are in `code/outputs/`.

## How to build the paper

Run `pdflatex logboundary.tex` three times in `paper/`. The reference list is written out in the source, so no
bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Claude Fable 5.2
(Anthropic) and Astra 6.2 (OpenAI), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
see the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Logarithmic Periods and an Exact Equilibrium Boundary in Cyclic Quitting Games.* Version 1.0, 11 December 2026. https://doi.org/10.5281/zenodo.25107858 (all versions); https://github.com/tatashbar/quitting-games-cyclic-boundary-logarithmic-periods.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
