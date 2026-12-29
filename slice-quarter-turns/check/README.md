# Sample checks of the 3x3x3 SQTM 25 proof (28 December 2026)

`samples.cpp` draws the positions, `wit.cpp` writes a word for each, and `replay.cpp` turns a 48-sticker cube with each word and checks the result and the length. `wit.cpp` uses the search tables; the other two share no code with the search.

| Sample | Claim | Positions | Confirmed | Wrong | Files |
|---|---|---|---|---|---|
| A: random members of planned blocks | at most 21 turns | 4,000 | 4,000 | 0 | A.txt, Aw.txt, witA.log |
| B: random positions with all six views open | at most 25 turns | 100 | 100 | 0 | B.txt, Bw.txt, witB.log |

Lengths of the words found (not shortest lengths):

- A: 21 turns 3,452; 20 turns 448; 19 turns 62; 18 turns 26; 17 turns 10; 16 turns 2.
- B: 25 turns 97; 24 turns 3.

Sample A was solved in two passes: first parts of 12 to 14 turns left 96 positions, and first parts of 14 to 16 turns solved all 96.

These are samples. They support the search but do not replace a second full search with separate code, which has not been done.
