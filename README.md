# dtwrb · Ruby 的動態時間扭曲（DTW）函式庫

[![DOI](https://zenodo.org/badge/1318584538.svg)](https://doi.org/10.5281/zenodo.25157570)

**English** · [中文](#中文)

## English

dtwrb aligns, averages and summarizes numeric sequences of unequal length in pure Ruby, with no
runtime dependencies. It requires Ruby 3.4 or later.

| Component                | Method                                                                                                               |
| ------------------------ | -------------------------------------------------------------------------------------------------------------------- |
| `DTW.align`, `.distance` | Exact dynamic time warping (Sakoe & Chiba, 1978), `symmetric1` step pattern (Giorgino, 2009)                         |
| `DTW::Bands`             | Sakoe–Chiba band (Sakoe & Chiba, 1978), slanted band, or any per-row window such as the Itakura (1975) parallelogram |
| `DTW.barycenter`         | DTW barycenter averaging, DBA (Petitjean, Ketterlin & Gançarski, 2011), median or mean                               |
| `DTW::Statistics`        | Median absolute deviation scaled to σ under normality (Rousseeuw & Croux, 1993)                                      |
| `DTW.medoid`             | Minimum total DTW distance over a deterministic subsample                                                            |

Alignment is exact. Approximations such as FastDTW are not offered: Wu and Keogh (2022) showed that
FastDTW is approximate and generally slower than exact DTW restricted to a band. Costs and paths
match dtw-python, the Python port of the R `dtw` package, on all 1,996 reference alignments. The
library uses no random numbers.

```sh
gem install dtwrb
```

### Alignment

A sequence is an Array of frames: scalars (`[0.0, 1.0]`) or equal-length vectors
(`[[0.0, 9.0], [1.0, 8.0]]`). With local distance `d`, the accumulated cost is

```text
D(i, j) = d(a_i, b_j) + min{ D(i-1, j-1), D(i, j-1), D(i-1, j) },   D(0, 0) = 0
```

so every step adds `d` once. The symmetric form of Sakoe and Chiba (1978), which weights the
diagonal step by 2 and normalizes by `n + m`, is not implemented. Among equal-cost predecessors the
path takes the diagonal first, then `(i, j − 1)`, then `(i − 1, j)`, compared on the floating-point
sums `D(predecessor) + d(a_i, b_j)`: the same order and comparison as dtw-python and R `dtw`.

```ruby
require "dtwrb"

a = [0.0, 1.0, 2.0, 3.0, 4.0]
b = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]

DTW.align(a, b).path  # => [[0, 0], [0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [4, 6]]
DTW.distance(a, b)    # => 0.0
```

| `DTW::Alignment` | Value                                                                       |
| ---------------- | --------------------------------------------------------------------------- |
| `path`           | 0-based index pairs `[i, j]` from `[0, 0]` to `[n − 1, m − 1]`; also `to_a` |
| `cost`           | `D(n, m)`                                                                   |
| `steps`          | cells on the path                                                           |
| `distance`       | `cost / steps`                                                              |
| `undefined?`     | true for `DTW::Alignment::UNDEFINED`: empty path, infinite cost             |

`distance` divides the cost of the path chosen by the tie rule by that path's length; it is not the
minimum cost per cell over all optimal paths. On `[0, 2, 0]` and `[0, 1, 0, 2]` two optimal paths of
cost 3 have 4 and 5 cells, and `distance` is `0.75`, not `0.6`. An empty input, or a window that
leaves no finite-cost path, gives `UNDEFINED`.

Local distances: `:euclidean` (default, L²), `:manhattan` (L¹), `:chebyshev` (L∞), `:cosine`
(1 − cos θ, range [0, 2]), or any object with `#call(frame_a, frame_b) -> Float`; frames are passed
to it as Arrays, including those of scalar sequences.

### Global constraints

| `band:`                                               | Admissible cells                                                                                                 |
| ----------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------- |
| `0.25` (default), any `Numeric` ratio, `:sakoe_chiba` | Sakoe–Chiba: `\|i − j\| ≤ r`, `r = max(⌈ratio · max(n, m)⌉, \|n − m\| + 1)`                                      |
| `:slanted`                                            | `\|j − c(i)\| ≤ r`, `c(i) = 1 + (i − 1)(m − 1)/(n − 1)`, `r = max(⌈ratio · max(n, m)⌉, ⌈(m − 1)/(2(n − 1))⌉, 1)` |
| `:unconstrained`, `nil`                               | all                                                                                                              |
| object with `#radius(n, m)`                           | `\|i − j\| ≤ max(radius, \|n − m\|)`                                                                             |
| object with `#bounds(i, n, m)`                        | columns `first..last` of row `i`, 1-based, inclusive; takes precedence over `#radius`                            |

The `|n − m| + 1` term keeps the Sakoe–Chiba band feasible, so the band stops constraining once the
lengths diverge: at `40 × 140` the radius is at least 101 at any ratio. The slanted band follows
the diagonal of the rectangle and gives `r = 35` there at ratio 0.25; its bounds are computed in
exact integer arithmetic, and it equals dtw-python's `slantedband` with `window_size = r`. It is
asymmetric for `n ≠ m`: on `[6, 6, 0]` and `[9, 8, 4, 7, 0, 0, 7, 1]` the distance is `2.75` one
way and `2.0` the other. `#bounds` expresses any window that admits one contiguous column range per
row; the specs build the Itakura (1975) parallelogram this way and check it against dtw-python's
`itakura` window.

### Barycenter averaging and medoid

`DTW.barycenter` starts from the medoid resampled to `length:` frames, aligns every observation to
the prototype, aggregates, per frame and coordinate, the values that the paths associate with it,
and repeats at most `iterations:` times or until the mean absolute update falls below `tolerance:`.
Petitjean et al. (2011) aggregate with the mean (`aggregator: :mean`); the default here is the
median. Its 50 % breakdown point bounds the share of corrupt values associated with a frame, not
the share of corrupt observations, because a path that stays on a frame contributes several values
to it. Dispersion per frame and coordinate is `DTW::Statistics.robust_sigma`, 1.4826 × MAD.

```ruby
observations = [
  [0.0, 1.0, 2.1, 3.0, 4.0],
  [0.0, 0.0, 1.2, 2.0, 3.1, 4.0],
  [0.0, 0.9, 2.0, 2.0, 2.9, 4.2],
  [0.1, 1.1, 2.0, 3.2, 4.0]
]

prototype = DTW.barycenter(observations, length: 5)
prototype.center                                                  # => [0.0, 1.05, 2.0, 3.05, 4.0]
prototype.dispersion.map { |s| s.round(3) }                       # => [0.0, 0.148, 0.0, 0.148, 0.0]
DTW.barycenter(observations, length: 5, aggregator: :mean).center # => [0.02, 1.05, 2.02, 3.05, 4.05]
DTW.medoid(observations)                                          # => [0.0, 0.0, 1.2, 2.0, 3.1, 4.0]
```

| Option             | Default                    | Meaning                                                           |
| ------------------ | -------------------------- | ----------------------------------------------------------------- |
| `length:`          | mean input length, rounded | frames in the prototype                                           |
| `aggregator:`      | `:median`                  | `:median`, `:mean` or any object with `#call(values) -> Float`    |
| `dispersion:`      | `:robust_sigma`            | `:robust_sigma`, `:standard_deviation` or any object with `#call` |
| `iterations:`      | `4`                        | maximum refinement passes                                         |
| `tolerance:`       | `1e-4`                     | mean absolute update that ends refinement early                   |
| `sample_size:`     | `12`                       | medoid candidates                                                 |
| `metric:`, `band:` | `:euclidean`, `0.25`       | as in `DTW.align`                                                 |

`DTW::Barycenter` carries `center`, `dispersion` (same shape), `count`, `length`, `dimension` and
`scalar?`; `nil` and empty inputs are skipped. The medoid is the observation with the smallest total
DTW distance to the others, computed over a uniform subsample of `sample_size` candidates, so it is
exact only up to that size.

`DTW::Statistics` provides `median`, `mean` (`nil` on empty input), `robust_sigma` and
Bessel-corrected `standard_deviation` (`0.0` for fewer than two values). `median_absolute_deviation`
and the keys `:median_absolute_deviation` and `:mad` are deprecated aliases of `robust_sigma` that
return the scaled value throughout 1.x. `DTW::Resampler.call(sequence, length)` interpolates
linearly and keeps both end frames. `DTW::Aligner`, `DTW::Medoid` and `DTW::BarycenterAveraging`
are immutable and reusable; `DTW::Alignment`, `DTW::Barycenter` and `DTW::Sample` are frozen `Data`
values.

| Error                         | Raised when                                                                              |
| ----------------------------- | ---------------------------------------------------------------------------------------- |
| `DTW::InvalidSequenceError`   | not an Array, a value that is not a finite number, or scalars mixed with vector frames   |
| `DTW::DimensionMismatchError` | compared frames differ in dimension                                                      |
| `DTW::EmptyInputError`        | `medoid` or `barycenter` receives no non-empty sequence                                  |
| `DTW::UnknownStrategyError`   | unknown metric, band or estimator name                                                   |
| `ArgumentError`               | negative band ratio, `iterations` or `tolerance`; non-positive `length` or `sample_size` |

### Verification

| Check                    | Result                                                                                                                                                                                                                                                      |
| ------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Reference implementation | 1,996 alignments from dtw-python 1.9.0 over 400 pairs, 5 window kinds, 4 metrics, 1–4 dimensions, lengths 1–40: largest relative error 4.0e-16 in cost and 2.2e-16 in `distance`; all 1,783 defined paths identical; all 213 infeasible windows `UNDEFINED` |
| Exhaustive oracle        | 1,120 random pairs of up to 8 × 8 frames under 5 window kinds: cost, path and tie choice equal to an enumeration of every admissible monotone path                                                                                                          |
| Specs                    | 295 examples, no Ruby warning under `-w -W:performance -W:strict_unused_block`; RBS signatures valid                                                                                                                                                        |
| Coverage                 | 394 of 394 lines, 108 of 109 branches (SimpleCov 1.3.2); the missed branch is DBA's fallback for a frame with no associated values                                                                                                                          |
| Mutation testing         | mutant 0.17.1, light operators, every spec selected for every subject: 2,954 of 3,233 mutations killed, 91.37 %                                                                                                                                             |
| Package                  | `gem build --strict` twice gives byte-identical archives                                                                                                                                                                                                    |

The fixtures, their generator and the command that rewrites them byte for byte are in
[spec/fixtures/dtw_python](spec/fixtures/dtw_python/README.md). The other rows are reproduced with:

```sh
bundle exec rspec
bundle exec rbs -I sig validate
ruby -rsimplecov -e 'SimpleCov.start { enable_coverage(:branch); add_filter("/spec/") }; load Gem.bin_path("rspec-core", "rspec")' spec
```

For mutation testing, add `gem "mutant-rspec", "0.17.1"` to the Gemfile and
`config.define_derived_metadata { |meta| meta[:mutant_expression] = "DTW*" }` to
`spec/spec_helper.rb`, then run

```sh
bundle exec mutant run --usage opensource --integration rspec --include lib --require dtwrb \
  --jobs 4 --mutation-timeout 60 'DTW*'
```

### Performance

| Operation                | Time                     | Memory         |
| ------------------------ | ------------------------ | -------------- |
| Unconstrained alignment  | O(n·m·D)                 | O(n·m)         |
| Banded alignment         | O(r·max(n, m)·D)         | O(n·m)         |
| Medoid over k sequences  | O(min(k, s)²) alignments | O(min(k, s))   |
| Barycenter, I iterations | O((I + 1)·k·n·m·D)       | O(n·m + L·D·k) |

`n`, `m` are sequence lengths, `D` the frame dimension, `r` the band radius, `s` the medoid sample
size, `L` the prototype length. A band shortens the computation but not the allocation: the cost
and step matrices are always `(n + 1) × (m + 1)`.

The table gives the median time per alignment, compared with dtw-python 1.9.0 (cost matrix filled
in C) and the C core of dtaidistance 2.5.1. The local distance is Euclidean, with values drawn
uniformly from [−3, 3]. dtwrb and dtw-python return cost and path; dtaidistance's `distance_fast`
returns the cost only. Δ cost is the largest relative difference from the dtwrb cost; the path is
compared with dtw-python's.

| n × m       | D   | Band          | dtwrb     | dtw-python | dtaidistance | dtwrb ÷ dtw-python | dtwrb ÷ dtaidistance | Δ cost | Same path |
| ----------- | --- | ------------- | --------- | ---------- | ------------ | ------------------ | -------------------- | ------ | --------- |
| 50 × 50     | 1   | none          | 192.0 µs  | 87.4 µs    | 6.3 µs       | 2.2×               | 30.4×                | 0      | yes       |
| 50 × 50     | 1   | 10 %, r = 5   | 47.1 µs   | 70.9 µs    | 3.1 µs       | 0.7×               | 15.0×                | 0      | yes       |
| 50 × 50     | 13  | none          | 494.0 µs  | 83.7 µs    | 10.7 µs      | 5.9×               | 46.2×                | 0      | yes       |
| 50 × 50     | 13  | 10 %, r = 5   | 118.1 µs  | 69.6 µs    | 4.9 µs       | 1.7×               | 24.1×                | 0      | yes       |
| 200 × 180   | 1   | none          | 2.24 ms   | 556.4 µs   | 67.5 µs      | 4.0×               | 33.2×                | 0      | yes       |
| 200 × 180   | 1   | 10 %, r = 21  | 560.0 µs  | 309.9 µs   | —            | 1.8×               | —                    | 0      | yes       |
| 200 × 180   | 13  | none          | 7.09 ms   | 597.6 µs   | 114.3 µs     | 11.9×              | 62.0×                | 0      | yes       |
| 200 × 180   | 13  | 10 %, r = 21  | 1.56 ms   | 339.6 µs   | —            | 4.6×               | —                    | 0      | yes       |
| 1000 × 1000 | 1   | none          | 59.32 ms  | 11.97 ms   | 1.85 ms      | 5.0×               | 32.0×                | 0      | yes       |
| 1000 × 1000 | 1   | 10 %, r = 100 | 12.42 ms  | 4.39 ms    | 336.6 µs     | 2.8×               | 36.9×                | 0      | yes       |
| 1000 × 1000 | 13  | none          | 189.67 ms | 13.47 ms   | 3.06 ms      | 14.1×              | 61.9×                | 0      | yes       |
| 1000 × 1000 | 13  | 10 %, r = 100 | 37.10 ms  | 6.08 ms    | 580.5 µs     | 6.1×               | 63.9×                | 0      | yes       |

"10 %" is the Sakoe–Chiba band at ratio 0.1, passed to dtw-python as `sakoechiba` with
`window_size = r` and to dtaidistance as `window = r + 1`. For `n ≠ m` dtaidistance measures its
window from two diagonals and admits other cells, so its entries in those two rows are empty. In
every comparable case the three libraries return the same cost to the last bit, and dtwrb returns
the same path as dtw-python in every case. dtwrb is faster than dtw-python only on the smallest
banded scalar problem, where Python call overhead dominates; elsewhere it is 1.7 to 14 times slower
than dtw-python and 15 to 64 times slower than dtaidistance, about 60 ns per cell for scalar frames
and 190 ns per cell for 13-dimensional frames.

Measured on 2026-12-13 on an Apple M5 Max (18 cores: 6 Super, 12 Performance; 128 GB), macOS
27.2.1, Ruby 4.0.10 with YJIT, Python 3.14.10, NumPy 2.5.5, SciPy 1.18.1. The measurements ran on a
shared, loaded machine: the 1-minute load average stayed between 13.9 and 19.7 during the run. To
spread the load evenly, the script runs 21 rounds; each round times every case once per library, in
an order that rotates between rounds, over a batch of at least 50 ms, and the table reports the
median over rounds. The script starts the Python side itself with `uv run --no-project --python 3.14 --with
dtw-python==1.9.0 --with dtaidistance==2.5.1 --with numpy==2.5.5 --with scipy==1.18.1`. On this
machine uv builds dtaidistance from source, and its C extension loads only with Homebrew's libomp
on the library path:

```sh
DYLD_LIBRARY_PATH="$(brew --prefix libomp)/lib" ruby --yjit benchmark/run.rb
```

`ROUNDS=n` changes the number of rounds. The `benchmark/` directory is not part of the gem.

### Limitations

- Pure Ruby and single-threaded: 1.7 to 14 times slower than dtw-python and 15 to 64 times slower
  than dtaidistance in the benchmark above.
- Memory is O(n·m) with or without a band.
- One step pattern, `symmetric1`. No `symmetric2` or slope-constrained patterns, no open-begin or
  open-end alignment, no subsequence search, no lower bounds or early abandoning.
- No built-in Itakura window; it takes a custom `#bounds` object.
- The Sakoe–Chiba band does not constrain pairs whose lengths differ by more than the radius. The
  slanted band depends on argument order, and so does `DTW.medoid` under it.
- `DTW.medoid` is exact only up to `sample_size` candidates.
- DBA is a heuristic: the prototype depends on the starting medoid and on the number of passes.

### Use

The pronunciation scorer of [taiwancards](https://github.com/taiwancards/taiwancards) builds one
DBA template per Taiwanese Mandarin syllable and tone from recordings of many speakers (12 MFCC
frames of 13 coefficients plus a 16-point F0 contour) and uses the stored dispersion to turn a
learner's DTW distance to the template into a z-score.

### References

- Giorgino, T. (2009). Computing and visualizing dynamic time warping alignments in R: The dtw
  package. _Journal of Statistical Software_, 31(7), 1–24. https://doi.org/10.18637/jss.v031.i07
- Itakura, F. (1975). Minimum prediction residual principle applied to speech recognition. _IEEE
  Transactions on Acoustics, Speech, and Signal Processing_, 23(1), 67–72.
  https://doi.org/10.1109/TASSP.1975.1162641
- Petitjean, F., Ketterlin, A., & Gançarski, P. (2011). A global averaging method for dynamic time
  warping, with applications to clustering. _Pattern Recognition_, 44(3), 678–693.
  https://doi.org/10.1016/j.patcog.2010.09.013
- Rousseeuw, P. J., & Croux, C. (1993). Alternatives to the median absolute deviation. _Journal of
  the American Statistical Association_, 88(424), 1273–1283.
  https://doi.org/10.1080/01621459.1993.10476408
- Sakoe, H., & Chiba, S. (1978). Dynamic programming algorithm optimization for spoken word
  recognition. _IEEE Transactions on Acoustics, Speech, and Signal Processing_, 26(1), 43–49.
  https://doi.org/10.1109/TASSP.1978.1163055
- Wu, R., & Keogh, E. J. (2022). FastDTW is approximate and generally slower than the algorithm it
  approximates. _IEEE Transactions on Knowledge and Data Engineering_, 34(8), 3779–3785.
  https://doi.org/10.1109/TKDE.2020.3033752

To cite dtwrb, use [CITATION.cff](CITATION.cff). Developed and maintained in Taipei, Taiwan, by
Den Patin 丁丹旭 (<hi@dpat.in>), independent researcher, linguist and software engineer.

### License

MIT — see [LICENSE](LICENSE).

## 中文

dtwrb 用純 Ruby 對長度不一的數值序列做對齊、平均跟摘要統計，沒有任何執行期相依套件。需要 Ruby
3.4 以上。

| 元件                     | 方法                                                                                                 |
| ------------------------ | ---------------------------------------------------------------------------------------------------- |
| `DTW.align`、`.distance` | 精確的動態時間扭曲（Sakoe 跟 Chiba，1978），`symmetric1` 步進模式（Giorgino，2009）                  |
| `DTW::Bands`             | Sakoe–Chiba 帶（Sakoe 跟 Chiba，1978）、斜帶，或任何逐列定義的視窗，例如 Itakura（1975）的平行四邊形 |
| `DTW.barycenter`         | DTW 重心平均 DBA（Petitjean、Ketterlin 跟 Gançarski，2011），用中位數或平均數彙整                    |
| `DTW::Statistics`        | 中位數絕對偏差，乘上常數後在常態分布下估計 σ（Rousseeuw 跟 Croux，1993）                             |
| `DTW.medoid`             | 在固定的子樣本裡找 DTW 距離總和最小的序列                                                            |

對齊算的是精確解，不提供 FastDTW 這類近似演算法：Wu 跟 Keogh（2022）指出 FastDTW 只是近似，
而且通常比加了帶狀限制的精確 DTW 還慢。1,996 組參考對齊的成本跟路徑，全部跟 dtw-python（R `dtw`
套件的 Python 移植版）一致。函式庫完全不用亂數。

```sh
gem install dtwrb
```

### 對齊

序列是時間點（frame）組成的陣列，時間點可以是純量（`[0.0, 1.0]`）或等長的向量
（`[[0.0, 9.0], [1.0, 8.0]]`）。局部距離記為 `d`，累積成本是

```text
D(i, j) = d(a_i, b_j) + min{ D(i-1, j-1), D(i, j-1), D(i-1, j) },   D(0, 0) = 0
```

所以每走一步只加一次 `d`。Sakoe 跟 Chiba（1978）的對稱形式把對角線那一步的權重設為 2，再除以
`n + m`，這裡沒有實作。前一格的累積成本相同時，路徑先選對角線，再來是 `(i, j − 1)`，最後是
`(i − 1, j)`；比較的是浮點數算出來的 `D(前一格) + d(a_i, b_j)`，順序跟比較方式都跟 dtw-python、
R `dtw` 一樣。

```ruby
require "dtwrb"

a = [0.0, 1.0, 2.0, 3.0, 4.0]
b = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]

DTW.align(a, b).path  # => [[0, 0], [0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [4, 6]]
DTW.distance(a, b)    # => 0.0
```

| `DTW::Alignment` | 內容                                                                          |
| ---------------- | ----------------------------------------------------------------------------- |
| `path`           | 從 `[0, 0]` 到 `[n − 1, m − 1]` 的索引對 `[i, j]`，從 0 開始算；`to_a` 也一樣 |
| `cost`           | `D(n, m)`                                                                     |
| `steps`          | 路徑經過的格數                                                                |
| `distance`       | `cost / steps`                                                                |
| `undefined?`     | 結果是 `DTW::Alignment::UNDEFINED`（路徑為空、成本無限大）時為 true           |

`distance` 是平手規則選出的那條路徑的成本除以路徑長度，不是所有最佳路徑裡每格成本的最小值。
以 `[0, 2, 0]` 跟 `[0, 1, 0, 2]` 為例，兩條最佳路徑成本都是 3，分別經過 4 格跟 5 格，`distance` 是
`0.75`，不是 `0.6`。輸入是空序列，或視窗裡沒有成本有限的路徑時，回傳 `UNDEFINED`。

局部距離：`:euclidean`（預設，L²）、`:manhattan`（L¹）、`:chebyshev`（L∞）、`:cosine`
（1 − cos θ，範圍 [0, 2]），或任何有 `#call(frame_a, frame_b) -> Float` 的物件；傳進去的時間點一律是
陣列，純量序列也一樣。

### 全域限制

| `band:`                                              | 允許的格子                                                                                                       |
| ---------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------- |
| `0.25`（預設）、任何 `Numeric` ratio、`:sakoe_chiba` | Sakoe–Chiba：`\|i − j\| ≤ r`，`r = max(⌈ratio · max(n, m)⌉, \|n − m\| + 1)`                                      |
| `:slanted`                                           | `\|j − c(i)\| ≤ r`，`c(i) = 1 + (i − 1)(m − 1)/(n − 1)`，`r = max(⌈ratio · max(n, m)⌉, ⌈(m − 1)/(2(n − 1))⌉, 1)` |
| `:unconstrained`、`nil`                              | 全部                                                                                                             |
| 有 `#radius(n, m)` 的物件                            | `\|i − j\| ≤ max(radius, \|n − m\|)`                                                                             |
| 有 `#bounds(i, n, m)` 的物件                         | 第 `i` 列的 `first..last` 欄，從 1 開始算、包含兩端；優先於 `#radius`                                            |

`|n − m| + 1` 這一項保證 Sakoe–Chiba 帶一定走得通，所以兩條序列長度差很多時，帶子就限制不了什麼：
`40 × 140` 時不管 ratio 多少，半徑至少是 101。斜帶沿著整個矩形的對角線走，同樣的情況在 ratio 0.25
時得到 `r = 35`；邊界用精確的整數運算算出，等同 dtw-python 的 `slantedband` 搭配 `window_size = r`。
`n ≠ m` 時斜帶不對稱：`[6, 6, 0]` 跟 `[9, 8, 4, 7, 0, 0, 7, 1]` 一個方向的距離是 `2.75`，反過來是
`2.0`。只要每一列允許的是一段連續的欄，都可以用 `#bounds` 表示；測試就是這樣建出 Itakura（1975）的
平行四邊形，再跟 dtw-python 的 `itakura` 視窗比對。

### 重心平均跟 medoid

`DTW.barycenter` 先把 medoid 重新取樣成 `length:` 個時間點當作原型，把每條觀測序列跟原型對齊，在原型
的每個時間點、每個維度彙整路徑對應過來的值，最多重複 `iterations:` 次，或在平均絕對更新量小於
`tolerance:` 時停止。Petitjean 等人（2011）用平均數彙整（`aggregator: :mean`），這裡預設用中位數。
中位數 50% 的崩潰點限制的是對應到同一個時間點的壞值比例，不是壞掉的觀測序列比例，因為路徑要是在某個
時間點停留好幾步，就會給它好幾個值。每個時間點、每個維度的離散程度用
`DTW::Statistics.robust_sigma`，也就是 1.4826 × MAD。

```ruby
observations = [
  [0.0, 1.0, 2.1, 3.0, 4.0],
  [0.0, 0.0, 1.2, 2.0, 3.1, 4.0],
  [0.0, 0.9, 2.0, 2.0, 2.9, 4.2],
  [0.1, 1.1, 2.0, 3.2, 4.0]
]

prototype = DTW.barycenter(observations, length: 5)
prototype.center                                                  # => [0.0, 1.05, 2.0, 3.05, 4.0]
prototype.dispersion.map { |s| s.round(3) }                       # => [0.0, 0.148, 0.0, 0.148, 0.0]
DTW.barycenter(observations, length: 5, aggregator: :mean).center # => [0.02, 1.05, 2.02, 3.05, 4.05]
DTW.medoid(observations)                                          # => [0.0, 0.0, 1.2, 2.0, 3.1, 4.0]
```

| 參數               | 預設                         | 說明                                                            |
| ------------------ | ---------------------------- | --------------------------------------------------------------- |
| `length:`          | 輸入序列的平均長度，四捨五入 | 原型的時間點數                                                  |
| `aggregator:`      | `:median`                    | `:median`、`:mean`，或任何有 `#call(values) -> Float` 的物件    |
| `dispersion:`      | `:robust_sigma`              | `:robust_sigma`、`:standard_deviation`，或任何有 `#call` 的物件 |
| `iterations:`      | `4`                          | 最多修正幾輪                                                    |
| `tolerance:`       | `1e-4`                       | 平均絕對更新量小於這個值就提早停                                |
| `sample_size:`     | `12`                         | medoid 的候選數                                                 |
| `metric:`、`band:` | `:euclidean`、`0.25`         | 跟 `DTW.align` 一樣                                             |

`DTW::Barycenter` 有 `center`、`dispersion`（形狀相同）、`count`、`length`、`dimension` 跟
`scalar?`；輸入裡的 `nil` 跟空陣列會跳過。medoid 是跟其他序列的 DTW 距離總和最小的那條觀測序列，只在
均勻抽出的 `sample_size` 條候選序列裡計算，所以候選數在這個上限以內才是精確解。

`DTW::Statistics` 提供 `median`、`mean`（空輸入回傳 `nil`）、`robust_sigma`，跟經 Bessel 校正
（除以 n − 1）的 `standard_deviation`（不到兩個值時回傳 `0.0`）。`median_absolute_deviation` 跟估計量
名稱 `:median_absolute_deviation`、`:mad` 是 `robust_sigma` 已棄用的別名，整個 1.x 都回傳乘過常數的值。
`DTW::Resampler.call(sequence, length)` 做線性內插，保留頭尾兩個時間點。`DTW::Aligner`、`DTW::Medoid`
跟 `DTW::BarycenterAveraging` 是不可變、可以重複使用的物件；`DTW::Alignment`、`DTW::Barycenter` 跟
`DTW::Sample` 是凍結的 `Data` 值物件。

| 錯誤                          | 什麼時候會丟出                                                                      |
| ----------------------------- | ----------------------------------------------------------------------------------- |
| `DTW::InvalidSequenceError`   | 不是陣列、有不是有限數字的值，或純量跟向量混在一起                                  |
| `DTW::DimensionMismatchError` | 比較的兩個時間點維度不同                                                            |
| `DTW::EmptyInputError`        | `medoid` 或 `barycenter` 拿不到任何非空序列                                         |
| `DTW::UnknownStrategyError`   | 不認得的距離、帶子或估計量名稱                                                      |
| `ArgumentError`               | band 的 ratio、`iterations` 或 `tolerance` 為負；`length` 或 `sample_size` 不是正數 |

### 驗證

| 檢查     | 結果                                                                                                                                                                                                              |
| -------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 參考實作 | dtw-python 1.9.0 在 400 組序列上算出的 1,996 組對齊，涵蓋 5 種視窗、4 種距離、1–4 維、長度 1–40：成本最大相對誤差 4.0e-16，`distance` 2.2e-16；1,783 條有定義的路徑全部相同；213 個走不通的視窗全部是 `UNDEFINED` |
| 窮舉檢驗 | 1,120 組隨機序列，最多 8 × 8 個時間點，5 種視窗：成本、路徑跟平手時的選擇，都跟列舉所有允許的單調路徑得到的結果相同                                                                                               |
| 測試     | 295 個 example，在 `-w -W:performance -W:strict_unused_block` 下沒有任何 Ruby 警告；RBS 型別簽章驗證通過                                                                                                          |
| 覆蓋率   | 394 行全部執行到，109 個分支執行到 108 個（SimpleCov 1.3.2）；沒執行到的是 DBA 在某個時間點沒有任何對應值時的備用分支                                                                                             |
| 變異測試 | mutant 0.17.1，light 運算子，每個 subject 都選上全部測試：3,233 個變異殺掉 2,954 個，91.37%                                                                                                                       |
| 套件     | `gem build --strict` 建兩次，檔案逐位元組相同                                                                                                                                                                     |

fixture 檔、產生它們的程式，跟逐位元組重建它們的指令，都放在
[spec/fixtures/dtw_python](spec/fixtures/dtw_python/README.md)。其他幾列這樣重現：

```sh
bundle exec rspec
bundle exec rbs -I sig validate
ruby -rsimplecov -e 'SimpleCov.start { enable_coverage(:branch); add_filter("/spec/") }; load Gem.bin_path("rspec-core", "rspec")' spec
```

變異測試要先在 Gemfile 加上 `gem "mutant-rspec", "0.17.1"`，在 `spec/spec_helper.rb` 加上
`config.define_derived_metadata { |meta| meta[:mutant_expression] = "DTW*" }`，再執行

```sh
bundle exec mutant run --usage opensource --integration rspec --include lib --require dtwrb \
  --jobs 4 --mutation-timeout 60 'DTW*'
```

### 效能

| 運算              | 時間                 | 記憶體         |
| ----------------- | -------------------- | -------------- |
| 無限制對齊        | O(n·m·D)             | O(n·m)         |
| 帶狀限制對齊      | O(r·max(n, m)·D)     | O(n·m)         |
| k 條序列的 medoid | O(min(k, s)²) 次對齊 | O(min(k, s))   |
| 重心平均，I 輪    | O((I + 1)·k·n·m·D)   | O(n·m + L·D·k) |

`n`、`m` 是序列長度，`D` 是時間點的維度，`r` 是帶子半徑，`s` 是 medoid 的子樣本大小，`L` 是原型長度。
帶狀限制能縮短計算時間，但不會減少配置的記憶體：成本矩陣跟步進矩陣一律是 `(n + 1) × (m + 1)`。

下表是每次對齊時間的中位數，比較對象是 dtw-python 1.9.0（成本矩陣用 C 填）跟 dtaidistance 2.5.1 的
C 核心。局部距離用歐氏距離，數值從 [−3, 3] 均勻抽樣。dtwrb 跟 dtw-python 回傳成本跟路徑；
dtaidistance 的 `distance_fast` 只回傳成本。Δ 成本是跟 dtwrb 成本的最大相對差；路徑跟 dtw-python 的比。

| n × m       | D   | 帶子         | dtwrb     | dtw-python | dtaidistance | dtwrb ÷ dtw-python | dtwrb ÷ dtaidistance | Δ 成本 | 路徑相同 |
| ----------- | --- | ------------ | --------- | ---------- | ------------ | ------------------ | -------------------- | ------ | -------- |
| 50 × 50     | 1   | 無           | 192.0 µs  | 87.4 µs    | 6.3 µs       | 2.2×               | 30.4×                | 0      | 是       |
| 50 × 50     | 1   | 10%，r = 5   | 47.1 µs   | 70.9 µs    | 3.1 µs       | 0.7×               | 15.0×                | 0      | 是       |
| 50 × 50     | 13  | 無           | 494.0 µs  | 83.7 µs    | 10.7 µs      | 5.9×               | 46.2×                | 0      | 是       |
| 50 × 50     | 13  | 10%，r = 5   | 118.1 µs  | 69.6 µs    | 4.9 µs       | 1.7×               | 24.1×                | 0      | 是       |
| 200 × 180   | 1   | 無           | 2.24 ms   | 556.4 µs   | 67.5 µs      | 4.0×               | 33.2×                | 0      | 是       |
| 200 × 180   | 1   | 10%，r = 21  | 560.0 µs  | 309.9 µs   | —            | 1.8×               | —                    | 0      | 是       |
| 200 × 180   | 13  | 無           | 7.09 ms   | 597.6 µs   | 114.3 µs     | 11.9×              | 62.0×                | 0      | 是       |
| 200 × 180   | 13  | 10%，r = 21  | 1.56 ms   | 339.6 µs   | —            | 4.6×               | —                    | 0      | 是       |
| 1000 × 1000 | 1   | 無           | 59.32 ms  | 11.97 ms   | 1.85 ms      | 5.0×               | 32.0×                | 0      | 是       |
| 1000 × 1000 | 1   | 10%，r = 100 | 12.42 ms  | 4.39 ms    | 336.6 µs     | 2.8×               | 36.9×                | 0      | 是       |
| 1000 × 1000 | 13  | 無           | 189.67 ms | 13.47 ms   | 3.06 ms      | 14.1×              | 61.9×                | 0      | 是       |
| 1000 × 1000 | 13  | 10%，r = 100 | 37.10 ms  | 6.08 ms    | 580.5 µs     | 6.1×               | 63.9×                | 0      | 是       |

「10%」是 ratio 0.1 的 Sakoe–Chiba 帶，傳給 dtw-python 的是 `sakoechiba` 搭配 `window_size = r`，
傳給 dtaidistance 的是 `window = r + 1`。`n ≠ m` 時 dtaidistance 從兩條對角線量視窗，允許的格子不一樣，
所以那兩列的 dtaidistance 欄位留空。所有可以比較的情況下，三個函式庫算出的成本連最後一個位元都相同，
dtwrb 的路徑也全部跟 dtw-python 相同。dtwrb 只有在最小的那組純量、帶狀限制問題上比 dtw-python 快，
因為那裡時間主要花在 Python 呼叫的 overhead 上；其他情況比 dtw-python 慢 1.7 到 14 倍，比
dtaidistance 慢 15 到 64 倍，純量時間點每格約 60 ns，13 維時間點每格約 190 ns。

2026-12-13 在 Apple M5 Max（18 核：6 個 Super、12 個 Performance；128 GB）、macOS 27.2.1 上量測，
Ruby 4.0.10 開 YJIT，Python 3.14.10、NumPy 2.5.5、SciPy 1.18.1。這臺機器同時有其他工作在跑，負載不低：
量測期間 1 分鐘平均負載在 13.9 到 19.7 之間。為了讓負載平均分攤，腳本跑 21 輪；每一輪把每個情況在每個
函式庫各量一次，順序每輪輪替，每次量至少 50 ms 的批次，表格取各輪的中位數。腳本自己用
`uv run --no-project --python 3.14 --with dtw-python==1.9.0 --with dtaidistance==2.5.1 --with numpy==2.5.5 --with scipy==1.18.1`
啟動 Python 那一端。在這臺機器上 uv 會從原始碼編譯 dtaidistance，它的 C 擴充模組要在函式庫路徑上找得到
Homebrew 的 libomp 才載入得了：

```sh
DYLD_LIBRARY_PATH="$(brew --prefix libomp)/lib" ruby --yjit benchmark/run.rb
```

用 `ROUNDS=n` 可以改輪數。`benchmark/` 目錄不會打包進 gem。

### 限制

- 純 Ruby、單執行緒：在上面的效能測試裡比 dtw-python 慢 1.7 到 14 倍，比 dtaidistance 慢 15 到 64 倍。
- 不管有沒有帶狀限制，記憶體都是 O(n·m)。
- 只有 `symmetric1` 一種步進模式。沒有 `symmetric2` 或限制斜率的步進模式，沒有起點或終點不固定的對齊，
  沒有子序列搜尋，也沒有下界或提早放棄。
- 沒有內建 Itakura 視窗，要自己寫有 `#bounds` 的物件。
- 兩條序列長度差超過半徑時，Sakoe–Chiba 帶就限制不了。斜帶跟參數順序有關，用斜帶時 `DTW.medoid` 也是。
- `DTW.medoid` 只有在候選數不超過 `sample_size` 時才是精確解。
- DBA 是啟發式演算法：原型會受起始的 medoid 跟修正輪數影響。

### 應用

[taiwancards](https://github.com/taiwancards/taiwancards) 的發音評分器替臺灣華語的每個音節、聲調組合，
用多位語者的錄音建一個 DBA 範本（12 個 MFCC 音框、每框 13 個係數，加上 16 點的基頻曲線），再用存下來的
離散程度，把學習者跟範本的 DTW 距離換算成 z 分數。

### 參考文獻

- Giorgino, T. (2009). Computing and visualizing dynamic time warping alignments in R: The dtw
  package. _Journal of Statistical Software_, 31(7), 1–24. https://doi.org/10.18637/jss.v031.i07
- Itakura, F. (1975). Minimum prediction residual principle applied to speech recognition. _IEEE
  Transactions on Acoustics, Speech, and Signal Processing_, 23(1), 67–72.
  https://doi.org/10.1109/TASSP.1975.1162641
- Petitjean, F., Ketterlin, A., & Gançarski, P. (2011). A global averaging method for dynamic time
  warping, with applications to clustering. _Pattern Recognition_, 44(3), 678–693.
  https://doi.org/10.1016/j.patcog.2010.09.013
- Rousseeuw, P. J., & Croux, C. (1993). Alternatives to the median absolute deviation. _Journal of
  the American Statistical Association_, 88(424), 1273–1283.
  https://doi.org/10.1080/01621459.1993.10476408
- Sakoe, H., & Chiba, S. (1978). Dynamic programming algorithm optimization for spoken word
  recognition. _IEEE Transactions on Acoustics, Speech, and Signal Processing_, 26(1), 43–49.
  https://doi.org/10.1109/TASSP.1978.1163055
- Wu, R., & Keogh, E. J. (2022). FastDTW is approximate and generally slower than the algorithm it
  approximates. _IEEE Transactions on Knowledge and Data Engineering_, 34(8), 3779–3785.
  https://doi.org/10.1109/TKDE.2020.3033752

引用 dtwrb 請用 [CITATION.cff](CITATION.cff)。dtwrb 由獨立研究者、語言學家兼軟體工程師 Den Patin 丁丹旭
（<hi@dpat.in>）在臺灣臺北開發跟維護。

### 授權條款

MIT，詳見 [LICENSE](LICENSE)。
