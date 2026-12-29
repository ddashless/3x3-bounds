# 3x3x3: at most 25 slice quarter turns (SQTM)

**Status.** Computer proof, from one complete run on 8 machines with 4 cores and 16 GB each. **The search has not been repeated with separate code**, see [What was checked separately](#what-was-checked-separately). Nobody outside has reviewed this, and nothing here is checked in Lean.

**Claim.** Count a quarter turn of a face or a slice as one turn and a half turn as two; turning the whole cube is free. Then every position of the 3x3x3 can be solved in at most 25 turns. The [speedsolving wiki](https://www.speedsolving.com/wiki/index.php/SQTM) lists 20 to 26. We found no published upper bound below 26.

The method is that of Rokicki, Kociemba, Davidson and Dethridge. See the [credits](../README.md#credits).

## Set-up

Positions are taken with fixed centres, so a slice turn is the pair of opposite face turns that gives the same position. H has 19,508,428,800 elements and 2,217,093,120 cosets, here called blocks. A position has six views: the position and its inverse, each seen along three axes. All six need the same number of turns.

## Steps

1. **Groups** (`search/run.cpp`). `search/plan.txt` lists 1,141 groups. A group is 16 blocks that differ by the turns of one axis, 4 x 4 of them. For every position in these blocks a solution within 21 turns was found, except for 53,837,924 listed ones, the leftovers. They are counted per group in `groups.csv`.
2. **Cover** (`search/par.h`). Every block that is within 4 turns of a planned block, or of one of its 16 symmetric images, is covered. Its positions are within 21 + 4 = 25, unless the route leads to a leftover. 2,138,467,464 blocks are covered and 78,625,656 (3.546%) stay open.
3. **Leftovers** (`search/fix.cpp`, results in `leftovers/`, 8 shares). A position with a covered view is fine if one of its covered views leads to something that is not a leftover. All positions for which this fails were found by going back from the leftovers along every route: 31,445 positions. Each was solved within 25 directly (`leftovers/lf.sh`, `leftovers/lf.log`), 0 left.
   The shares add up to 54,196,050 leftovers, not 53,837,924, because 284 planned blocks occur in several forms under symmetry and are followed once for each form. A recount gives exactly 54,196,050.
4. **Positions with all six views open** (`search/six5.cpp`, `search/qjoin.py`). There are 934,778 corner states up to the 48 symmetries and inversion. For each one, all edge states with six open views were listed and tried with first parts of 9 to 11 turns. Symmetric corner states keep one position per orbit. 105,801,183 positions were left, in 935 parts.
5. **Solving them** (`search/solv4.cpp`, `search/solv6.cpp`). First parts of 12 and 13 turns left 1,161 positions, counted per part in `last-positions/open-after-13.csv`. First parts of 14 and 15 turns (`search/solv5.cpp`) left 0 (`last-positions/fin.log`).

Every position has either a covered view (steps 1 to 3) or six open views (steps 4 and 5), so all are within 25.

## Checks inside the run

- All 1,141 group files, 935 parts and 8 shares are present, with matching headers and sizes. Every share reports 78,625,656 open blocks, 0 missing groups and DONE.
- With nothing covered, the join counts 980,995,276,800 edge states per corner state, which is exactly 12! x 2^11. The corner classes add up to 88,179,840.
- `search/fix.cpp` found all 3,000 planted test positions.
- Part 0 was first done by hand in steps. Another machine repeated it with the normal programs and got the same 50 open positions, which were then solved (`last-positions/solv0.log`, `solv0b.log`).

## What was checked separately

The programs in `check/` model the cube as 48 stickers. `covercheck.cpp`, `samples.cpp` and `replay.cpp` share no code with the search.
- `covercheck.cpp` rebuilds the cover from `search/plan.txt` and gets the same 78,625,656 open blocks.
- `samples.cpp` drew 100 random positions with all six views open. The join lists all 100. `wit.cpp`, which uses the search tables, wrote a solution for each, and `replay.cpp` confirmed all 100: 97 words of 25 turns and 3 of 24. These are the lengths found, not shortest lengths.
- `samples.cpp` also drew 4,000 random members of planned blocks (claim: within 21). `replay.cpp` confirmed a word of at most 21 turns for each of them, 0 wrong. Details: [check/README.md](check/README.md).

A first version of `samples.cpp` drew block members without the parity rule, so about half of them could not be reached by turns. The check stopped on them. The fault was in the sampler only, and it was corrected before the results above were used.

Not done: a second complete search with separately written code.


## What is not in this repository

These files were too large to include. The programs make them again.

- The 1,141 files of leftovers from step 1 (about 410 MB). `groups.csv` has the number of leftovers and the SHA-256 of each file.
- The 105,801,183 positions between steps 4 and 5 (about 1.3 GB). They were deleted after step 5, and only the total was kept. So the link between those two steps rests on the counts above, and the logs of most parts were not kept.

`python3 check_logs.py` checks in a second that the saved counts add up and that nothing was left open. It does not repeat the search.

## Running it again

This needs an x86 processor with AVX-512 VBMI and GFNI, 4 cores, 16 GB of memory and 60 GB of disk. The whole run on 8 machines took about 34 hours from start to end.

    cd search
    for x in mk9 run fix six5 solv5 solv6; do g++ -w -O3 -march=native -fopenmp $x.cpp -o $x; done
    mkdir -p groups six end queue
    ./mk9 9 comp9.bin                                   # must end with "kept 358555537"
    ./run plan.txt 0 1 groups 1000000                   # step 1; share 0 of 1
    ./fix plan.txt groups f0.bin 0 1                    # step 3
    ./six5 plan.txt 0 1 six 1000000                     # step 4, then qjoin.py
    ./solv6 six end queue one 1000000                   # step 5

`leftovers/lf.sh` shows how the positions of step 3 were solved, and with the same limits (`RLO=14 RHI=15`) `solv5` solved the last 1,161. `plan.txt` was made with `plan7.cpp`. How it was made does not matter for the proof, because the cover is checked on the list as saved.
Most parts of step 4 were done with `six5.cpp`, and earlier ones with `six4.cpp`, `six4p.cpp` and `six4q.cpp`, which do the same work with other ways of sharing it between machines. Step 5 was done partly with `solv4.cpp` and partly with `solv6.cpp`. Which part came from which version was not recorded for all parts.
