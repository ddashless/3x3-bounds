# 3x3x3: upper bounds for God's number

| Metric | Bound | Previously listed | Here | Proof | In Lean 4 |
|---|---|---|---|---|---|
| Axial turns (ATM) | upper | 20 | **19** | [axial-turns/PROOF.md](axial-turns/PROOF.md) | no |
| Slice quarter turns (SQTM) | upper | 26 | **25** | [slice-quarter-turns/PROOF.md](slice-quarter-turns/PROOF.md) | no |

- **ATM:** one move turns the two opposite faces of one axis by any amounts, not both zero.
- **SQTM:** a quarter turn of a face or of a middle slice is one move, and a half turn is two. Turning the whole cube is free.

"Previously listed" is what the [speedsolving wiki](https://www.speedsolving.com/wiki/index.php/God%27s_Algorithm) showed when we started, read on 26 December 2026. That page changes, so look there for the current values. We have no new lower bounds.

**Status.** These are computer proofs. Nobody outside has reviewed them. The programs and this text were written with an AI system. Nothing here is checked in Lean.

| | Evidence |
|---|---|
| ATM 19 | The whole search was run in full by two separately written programs |
| SQTM 25 | **One** complete run. There was no second full search with separate code. Separate code checked the cover in full, and the search on samples only |

Each folder has its own proof, programs and logs, and does not need the other.

## Credits

Names are the ones shown on the pages. None of these people took part in this work or has reviewed it.

- **Herbert Kociemba**: the subgroup <U, D, F2, B2, L2, R2>, from his two-phase algorithm. The blocks here are its cosets.
- **Tomas Rokicki, Herbert Kociemba, Morley Davidson and John Dethridge**: the method. They solved whole cosets of this subgroup at a time, and picked which ones to solve by a set cover up to symmetry, to prove that [20 face turns are enough](https://www.cube20.org/) (July 2010). Rokicki described solving whole cosets in [Twenty-Five Moves Suffice for Rubik's Cube](https://arxiv.org/abs/0803.3435) (2008). Their 20 is also the previously listed bound here.
- **Tomas Rokicki and Morley Davidson**: [26 quarter turns are enough](https://www.cube20.org/qtm/). The listed 26 for SQTM equals it, and it holds there too, because every quarter-turn solution is also an SQTM solution.

New here, as far as we know, are the use for these two metrics, the groups of 16 blocks, the treatment of leftovers and the join of six views for SQTM, and the programs. No code or tables were copied.
