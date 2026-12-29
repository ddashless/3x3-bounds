# At most 19 axial turns

One move turns the two opposite faces of one axis by any amounts, not both zero. There are 45 such moves. `final.txt` is the list of everything the search had to show.

**Status.** Every line of the list was shown by one program and then again, in full, by a second one written separately. Neither found an open position. Nobody outside has reviewed this, and nothing here is checked in Lean.

## How sure is each part?

| Step | Evidence |
|---|---|
| The list covers every position | Two separately written programs, both with 0 blocks uncovered (`logs/cover_final.log`, `recheck/cover.log`) |
| Each of the 5,600 lines of the list holds | Two separately written programs, each run in full on all 5,600 lines, with none failed |
| The argument that joins the two | By hand, below |

## Quick check

`python3 check_logs.py` checks in a second that the saved logs cover the whole list with nothing left open. It does not repeat the search.

## Argument

The method is that of Rokicki, Kociemba, Davidson and Dethridge for face turns, on Kociemba's subgroup. See the credits in [README.md](../README.md#credits).

1. H = <U, D, F2, B2, L2, R2> has 19,508,428,800 positions. It splits all positions into 2,217,093,120 blocks of that size.
2. Take a block, and the 15 blocks reached from it by the turns of one axis. This is a **group** of 16 blocks. Any two of them are one move apart, and one coordinate h in H names a position in each of the 16.
3. For a group, the search shows that every h is solved within 15 moves in at least one of the 16 blocks. The same h in the other 15 blocks is one move away. So all 16 blocks are within 16 moves.
4. Every block within 3 moves of one of the 16 is then within 19 moves. The 16 symmetries of the cube that keep the U/D axis also keep H and the length of a solution, so the images of a group count too.
5. The list has 5,551 groups, and 49 single blocks shown directly to be within 19 moves. Together they cover all 2,217,093,120 blocks.

No position is left out, no parity is assumed, and inverses are not used.

## The list

`final.txt` has 5,600 lines: `id axis n`, then n moves. A move `ax a b` turns the + face of an axis by a and the - face by b clockwise quarter turns, each seen from outside. The axes are 0 = R/L, 1 = U/D, 2 = F/B.
The n moves, applied to a solved cube, give one block. An axis of 0 to 2 means its whole group, and -1 means that block alone.

The plan had 5,557 groups (`search/plan.txt`). Six of them, lines 4000, 4200, 4746, 5553, 5555 and 5556, lie near the solved block, where the group program is very slow. They were stopped and are **not** used. Without them 237 blocks are uncovered, or 49 up to symmetry. Those are the 49 single blocks, and each was shown in full.

## How a group is closed

`search/run.cpp`, with `cl3.h` and `pos.h`:
- List all move sequences of 4 to 12 moves that enter H, from 4 or more of the 16 blocks. Mark each h they reach in a bitmap of 19.5 billion bits.
- Extend by the moves inside H, up to 15 moves. A bit is set only when a sequence exists, so a missed sequence can only leave more work and cannot make the result wrong.
- For each h still open, usually a few hundred, search for a solution of at most 15 moves in any of the 16 blocks. A group is logged `ok` only when none is left.

`search/one.cpp` does the same for a single block up to 19 moves, and takes nothing from its neighbours.

## Checks of the first program

- **Cover:** `search/check_final.cpp` shares no code with the search. It models the stickers in space, reads `final.txt` and counts the uncovered blocks: 0.
- **Solutions:** 6,000 random positions from 300 random groups were written out with a solution of at most 15 moves and replayed on a separate sticker model. All were correct (`logs/sample.txt`, `search/check_sample.py`).
- **Bitmap:** 2,970 random marked positions, from 3 groups and 6 single blocks, were solved within the marked number of moves and replayed (`marktest/`). This is a sample. Marks at 15 moves in groups, and above 15 in single blocks, were not sampled.

## Second program

`recheck/` was written without reading the first program or its notes. Its only input is the list and the definitions of a move, a block and the claim.

It ran all 5,600 lines of the list: 5,551 groups within 15 moves and 49 single blocks within 19. All passed. This took about 38 hours on 4 cores, spread over four machines that ran the same program.

- **Leftovers:** in most groups the table steps leave some positions open, 19,087,490 in all. Each was solved within 15 moves, by a table lookup after at most 4 extra moves or by a direct search whose answer is replayed. The single blocks were all complete at 16 to 18 moves.
- **Coverage of the logs:** `recheck/verify_logs.py` reads every log line strictly and compares it with the list: 0 bad lines, 0 missing (`recheck/logs/verify.out`).
- **Shared with the first program:** the list, the subgroup H, the numbering of the blocks, and the argument above. The list itself does not need to be trusted, because its cover and all its lines were checked again.
- **Same project:** it was written with the same AI system, so it is not an outside review.
- **Cover:** `recheck/cover.cpp` counts again: 0 blocks uncovered (`recheck/cover.log`).
- **Tests:** word counts agree with a separate sticker model (`stickers.py`). Four million random entries of the table at each of four levels were compared with the definition, with none wrong (`test3.out`). None of 200,000 planted positions was missed. 300 written-out solutions were replayed, all correct (`solcheck.py`).

## Running it

This needs an x86 processor with AVX-512 VBMI and GFNI, and 15 GB of memory. The first program took about 25 hours on 4 cores.

    cd search && ln -s ../logs logs
    g++ -w -O3 -march=native -fopenmp run.cpp -o run
    ./run plan.txt 0 1 new.log                     # all groups; skips those in logs/atm-first.log
    g++ -w -O3 -march=native -fopenmp one.cpp -o one && ./one rest2.txt single.log 8
    g++ -O3 -march=native -fopenmp check_final.cpp -o check_final && ./check_final ../final.txt     # about 10 minutes

The list itself came from `./plan2 3000 200 6900`, with its output `plan2.txt` renamed to `plan.txt`. Whether a rerun gives the same list was not tested. That does not matter for the proof, because the cover is checked on the list as saved.

## Which program made which log

The solving code and its headers were the same throughout. The programs differed only in which groups they skipped and in what order they ran.

| Log | Program |
|---|---|
| `atm-first.log` | an earlier `run.cpp`, which did not read this log when it was resumed |
| `atm-0.log` to `atm-3.log` | `run.cpp`; from some point on, `run0.cpp` for share 0 |
| `atm-0-tail.log` | two slightly earlier builds of `run-tail.cpp`, which works from the end of the share to the start |
| `atm-1-tail.log` | a copy of `run.cpp` with the loop reversed; that copy was not kept |
| `atm-2-tail.log`, `atm-3-tail.log` | `run-tail.cpp` |
| `atm-single.log` | `one.cpp`, first with 11 as its last argument and then with 8; the log may mix both |

387 lines of `atm-0-tail.log` were also copied into `atm-0.log`, so those groups appear in both files.

The second program, in `recheck/logs/`:

| Log | Program |
|---|---|
| `part0.log` to `part2.log` | `run.cpp` on every 4th line of `main.txt`. The first lines (fewer than 100, 93 and 126) and group 1816 came from `first-version/` |
| `part3.log`, `tail3.log` | the same for the last quarter, split into `main3a.txt` and `tail3.txt` |
| `special.log` | `run-special.cpp` on `special.txt`: the 49 single blocks and 5 slow groups |
| `rerun0.log` to `rerun2.log` | `run.cpp` on `rerun.txt`: 371 early groups, including all that came from `first-version/`. All passed again |

After the first version, leftover positions were made faster to solve and the word search was capped. Later only the limit for searching one move deeper changed, from 100000 to 35000. To run it again (13 GB of memory, AVX-512):

    cd recheck
    ./go.sh 0                                      # and 1, 2, 3; start each again until it prints ALL DONE
    g++ -O3 -march=native -fopenmp -funroll-loops run-special.cpp -o runv && ./runv special.txt special.log 0 1 6900

