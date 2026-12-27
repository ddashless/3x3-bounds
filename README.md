# 3x3x3: every position can be solved in 19 axial turns

One move turns the two opposite faces of one axis by any amounts, not both zero. There are 45 such moves. The speedsolving wiki calls this the axial turn metric (ATM).

| | Previously listed | Here |
|---|---|---|
| Upper bound | 20 | **19** |
| Lower bound | 16 | not changed |

Listed bounds: [speedsolving wiki](https://www.speedsolving.com/wiki/index.php/God%27s_Algorithm), read on 26 December 2026. The 20 is the [face-turn result](https://www.cube20.org/) of Rokicki, Kociemba, Davidson and Dethridge: every face turn is also one axial turn.

**Status.** This is a computer proof. Nobody outside has reviewed it. The programs and this text were written with an AI system. Nothing here is checked in Lean.

- The argument and the search are in [PROOF.md](PROOF.md).
- `final.txt` is the list of everything the search had to show.

## How sure is each part?

| Step | Evidence |
|---|---|
| The list covers every position | Two separately written programs, both with 0 blocks uncovered (`logs/cover_final.log`, `recheck/cover.log`) |
| Each of the 5,600 lines of the list holds | Two separately written programs, each run in full on all 5,600 lines, with none failed |
| The argument that joins the two | By hand, in `PROOF.md` |

## Quick check

`python3 check_logs.py` checks in a second that the saved logs cover the whole list with nothing left open. It does not repeat the search.

## Credits

Names are the ones shown on the posts. None of these people took part in this work or has reviewed it.

- **Herbert Kociemba**: the subgroup <U, D, F2, B2, L2, R2>, from his two-phase algorithm. The blocks here are its cosets.
- **Tomas Rokicki, Herbert Kociemba, Morley Davidson and John Dethridge**: the method. They solved whole cosets of this subgroup at a time, and picked which ones to solve by a set cover up to symmetry, to prove that [20 face turns are enough](https://www.cube20.org/) (July 2010). Rokicki described solving whole cosets in [Twenty-Five Moves Suffice for Rubik's Cube](https://arxiv.org/abs/0803.3435) (2008). Their 20 is also the previously listed bound here.

New here are the use for axial turns, the groups of 16 blocks, and the programs. No code or tables were copied.
