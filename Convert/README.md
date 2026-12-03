# Converting DST to RUS

Compile the module first (see [`mc_gen`](../mc_gen/README.md)).

## Single DST file
Use the `Fun4Test.C` macro. It does not run reconstruction or vertexing, so the input must be an already vertexed DST file.

```bash
cd Convert
root -b Fun4Test.C
```

## Many DST files (locally or on the grid)
```bash
./gridsub.sh -j 1-5 -g -o
```

| Option | Meaning |
|--------|---------|
| `-j A-B` | Process input files A to B of the list. Indices start at 0, so `-j 1-5` runs the 2nd to the 6th line. Default: all files |
| `-g` | Submit to the grid (default: run locally) |
| `-o` | Overwrite existing output |
| `-n NAME` | Job name, used for the output directory (default set in `gridsub.sh`) |
| `-p` | Force output to PNFS |
| `-m N` | Maximum number of jobs |

The list of input DST files is set by `LIST_VEC` at the top of `gridsub.sh` (one path per line); edit it to point to your list.
