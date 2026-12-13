# Reference alignments from dtw-python

`random.json` and `ties.json` hold alignments computed by
[dtw-python](https://dynamictimewarping.github.io/) (Giorgino, 2009), the Python port of the R
`dtw` package. `spec/dtwrb/reference_spec.rb` checks every result against `DTW::Aligner`: cost
and normalized distance to a relative error of 1e-9, the warping path exactly, and an undefined
alignment wherever dtw-python finds no admissible path. dtw-python runs only here, to write the
files; the gem and its specs never load it.

## How they were made

| Tool       | Version |
| ---------- | ------- |
| Python     | 3.14.10 |
| dtw-python | 1.9.0   |
| NumPy      | 2.5.5   |
| SciPy      | 1.18.1  |

From the repository root:

```sh
uv run --no-project --python 3.14 --with dtw-python==1.9.0 --with numpy==2.5.5 --with scipy==1.18.1 \
  python -I spec/fixtures/dtw_python/generate.py
```

The generator is seeded, so the command rewrites both files byte for byte.

- `random.json`: 240 pairs of sequences with values drawn uniformly from [−3, 3] and rounded to
  six decimals. Lengths from 1 to 40, dimensions from 1 to 4, all four local distances. One pair
  fixes the slanted band on an 8 × 30 grid, where the diagonal crosses whole columns.
- `ties.json`: 160 pairs of integer sequences from {0, 1, 2, 3}, lengths 1 to 8, Manhattan,
  Euclidean and Chebyshev distances, where many cells have equal-cost predecessors. The first
  three pairs are the tie examples documented in the README.

## Format

Each case has the sequences `a` and `b` (scalars, or arrays of frames), the `metric`, and one
result per window:

| `band.kind`     | dtw-python call                                                                       |
| --------------- | ------------------------------------------------------------------------------------- |
| `unconstrained` | no window                                                                             |
| `sakoe_chiba`   | `sakoechiba`, `window_size = max(⌈ratio · max(n, m)⌉, abs(n − m) + 1)`                |
| `slanted`       | `slantedband`, `window_size = max(⌈ratio · max(n, m)⌉, ⌈(m − 1) / (2(n − 1))⌉, 1)`    |
| `radius`        | `sakoechiba`, `window_size = max(radius, abs(n − m))`, as for a custom `#radius` band |
| `itakura`       | `itakura`, reproduced in the specs as a custom band with `#bounds`                    |

The slanted window is dropped when either sequence has a single frame, as in the gem. The
Itakura window is used only where it admits the first cell, or where it excludes the last cell
too, because dtw-python seeds the first cell even when the window excludes it.

Every result uses the `symmetric1` step pattern and the metric's SciPy `cdist` name (`euclidean`,
`cityblock`, `chebyshev`, `cosine`). `cost` is dtw-python's `distance`. `distance` is that cost
divided by the number of cells on the path, the normalization of `DTW::Alignment#distance`;
dtw-python itself defines no normalized distance for `symmetric1`. `path` lists the steps from
`[0, 0]`: `D` advances both sequences, `A` only `a`, `B` only `b`. `ties` counts the cells on the
path where dtw-python had to choose among equal-cost predecessors. A window with no admissible
path has `null` in `cost`, `distance` and `path`.

## Reference

Giorgino, T. (2009). Computing and visualizing dynamic time warping alignments in R: The dtw
package. _Journal of Statistical Software_, 31(7), 1–24. https://doi.org/10.18637/jss.v031.i07
