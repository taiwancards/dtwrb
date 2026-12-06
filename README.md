# dtwrb · Ruby 的動態時間扭曲（DTW）函式庫

Dynamic time warping (DTW), DTW barycenter averaging (DBA) and robust dispersion for numeric
sequences: align two sequences of different length, average many into one prototype, and measure
how far they spread around it. Pure Ruby, no runtime dependencies.

給數值序列用的動態時間扭曲（DTW，也有人翻成動態時間校正）、DTW 重心平均（DBA）跟穩健的離散程度估計：
把兩條長度不同的序列對齊、把很多條序列平均成一條原型，再算出它們在原型周圍分散多少。純 Ruby，沒有任何
相依套件。

**English** · [中文](#中文)

## English

Comparing two sequences point by point assumes the same length and the same timing. Repeated
observations of one process break both: two utterances of one syllable, two executions of one
gesture or two runs of one machine cycle differ in duration and in local timing. DTW finds the
cheapest monotone, continuous alignment of two sequences, letting either stretch or compress
locally. DBA uses those alignments to average many variable-length observations into one
prototype sequence.

### Install

Ruby 3.4 or later.

```ruby
gem "dtwrb"
```

```ruby
require "dtwrb"
```

Everything is under the `DTW` module.

### Sequences

A sequence is an Array of frames, one per time step: scalar (`[0.0, 1.0, ...]`) or multivariate
(`[[0.0, 9.0], [1.0, 8.0], ...]`). Scalar input is read as one-dimensional frames and gives scalar
output. Frames compared with each other must have the same dimension. Every value must be a
finite number: NaN, ±Infinity, a non-numeric value, or a sequence that mixes scalars with vector
frames raises `DTW::InvalidSequenceError`.

### Alignment

Accumulated cost follows the standard recurrence with the symmetric step pattern
`{(1,1), (1,0), (0,1)}`:

```text
D(i, j) = d(a_i, b_j) + min{ D(i-1, j), D(i, j-1), D(i-1, j-1) }
```

`d` is the local distance between two frames.

```ruby
a = [0.0, 1.0, 2.0, 3.0, 4.0]
b = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]

DTW.distance(a, b)
# => 0.0

DTW.align(a, b).path
# => [[0, 0], [0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [4, 6]]
```

`b` is `a` with its first and last frame repeated. The lengths differ, so point-by-point
comparison is not defined; DTW reports a distance of zero and the path that shows it.

`DTW.align` returns a `DTW::Alignment`:

| Method       | Value                                                                       |
| ------------ | --------------------------------------------------------------------------- |
| `path`       | 0-based index pairs `[i, j]` from `[0, 0]` to `[n − 1, m − 1]`; also `to_a` |
| `cost`       | `D(n, m)`                                                                   |
| `steps`      | number of cells on the path                                                 |
| `distance`   | `cost / steps`, so a longer path is not penalized for adding more terms     |
| `undefined?` | true when no alignment exists                                               |

`DTW.distance(a, b)` is `DTW.align(a, b).distance`. If either sequence is empty, or no path with a
finite cost exists (see [Global constraint](#global-constraint)), the result is
`DTW::Alignment::UNDEFINED`: empty path, infinite `cost` and `distance`.

### Barycenter averaging

`DTW.barycenter` implements DBA (Petitjean, Ketterlin & Gançarski, 2011):

1. start from the medoid of the sample, resampled to the requested length;
2. align every observation to the prototype;
3. for each prototype frame and coordinate, aggregate the observation values that the warping
   paths associated with it;
4. repeat steps 2–3 at most `iterations` times, stopping earlier once the mean absolute update of
   a pass falls below `tolerance`.

The default aggregator is the median, not the arithmetic mean of the original formulation. Its
breakdown point is 50%, so a minority of corrupt observations cannot displace the prototype.
Dispersion is reported per frame and coordinate as `DTW::Statistics.robust_sigma`: the median
absolute deviation scaled by 1.4826, a consistent estimator of σ under normality.

```ruby
observations = [
  [0.0, 1.0, 2.1, 3.0, 4.0],
  [0.0, 0.0, 1.2, 2.0, 3.1, 4.0],
  [0.0, 0.9, 2.0, 2.0, 2.9, 4.2],
  [0.1, 1.1, 2.0, 3.2, 4.0]
]

prototype = DTW.barycenter(observations, length: 5)

prototype.center                             # => [0.0, 1.05, 2.0, 3.05, 4.0]
prototype.dispersion.map { |s| s.round(3) }  # => [0.0, 0.148, 0.0, 0.148, 0.0]
prototype.count                              # => 4
prototype.length                             # => 5
```

| Option             | Default                    | Meaning                                                           |
| ------------------ | -------------------------- | ----------------------------------------------------------------- |
| `length:`          | mean input length, rounded | frames in the prototype                                           |
| `aggregator:`      | `:median`                  | `:median`, `:mean` or any object with `#call(values) -> Float`    |
| `dispersion:`      | `:robust_sigma`            | `:robust_sigma`, `:standard_deviation` or any object with `#call` |
| `iterations:`      | `4`                        | most refinement passes                                            |
| `tolerance:`       | `1e-4`                     | mean absolute update of a pass that ends refinement early         |
| `sample_size:`     | `12`                       | medoid candidates, see [Medoid](#medoid)                          |
| `metric:`, `band:` | `:euclidean`, `0.25`       | as in `DTW.align`                                                 |

The result is a `DTW::Barycenter` with `center`, `dispersion` (same shape as `center`), `count`
(non-empty input sequences), `length`, `dimension` and `scalar?`. `nil` and empty arrays in the
input are skipped; if none is left, `DTW::EmptyInputError` is raised.

The mean-based formulation of the original paper:

```ruby
DTW.barycenter(observations, length: 5, aggregator: :mean).center
# => [0.02, 1.05, 2.02, 3.05, 4.05]
```

### Medoid

The medoid is the observation with the smallest total DTW distance to all others: the most central
real sequence, as opposed to a synthetic one. Exact selection costs O(k²) alignments, so candidates
are a uniform subsample of size `sample_size` (12 by default). Selection is deterministic; the
library uses no random numbers anywhere.

```ruby
DTW.medoid(observations)
# => [0.0, 0.0, 1.2, 2.0, 3.1, 4.0]
```

### Local distances

Any object that responds to `#call(frame_a, frame_b) -> Float` is accepted. Frames reach it as
Arrays, also for scalar sequences.

| Name         | Definition              | Notes                                    |
| ------------ | ----------------------- | ---------------------------------------- |
| `:euclidean` | L²                      | default                                  |
| `:manhattan` | L¹                      | less sensitive to one deviant coordinate |
| `:chebyshev` | L∞                      | worst-coordinate deviation               |
| `:cosine`    | 1 − cos θ, range [0, 2] | scale-invariant; compares direction only |

```ruby
DTW.distance(a, b, metric: :manhattan)
DTW.distance(a, b, metric: ->(x, y) { (x.first - y.first).abs })
```

### Global constraint

The Sakoe–Chiba band (Sakoe & Chiba, 1978) restricts the alignment to cells with `|i − j| ≤ r`,
which bounds the admissible warping and reduces the cost matrix to a diagonal strip:

```text
r = max( ⌈ratio · max(n, m)⌉, |n − m| + 1 )
```

The second term keeps at least one path feasible. It also means the band stops constraining once
the lengths diverge: at `n = 40, m = 140` the radius is at least 101 whatever the ratio, because
the strip must reach the far corner from the main diagonal.

The slanted band follows the diagonal of the rectangle instead of the main diagonal, so the
radius keeps its meaning at any length ratio:

```text
center(i) = 1 + (i − 1) · (m − 1) / (n − 1),   |j − center(i)| ≤ r
r         = max( ⌈ratio · max(n, m)⌉, ⌈½ · (m − 1) / (n − 1)⌉, 1 )
```

The second term is half a step of the diagonal, below which consecutive rows no longer overlap
and no path exists. On the same `40 × 140` pair a ratio of `0.25` gives `r = 35` instead of `101`.

The slanted band is asymmetric: the first sequence indexes the rows and the radius is measured
along the second, so for `n ≠ m` swapping the arguments changes the admissible cells. On `[6, 6, 0]`
and `[9, 8, 4, 7, 0, 0, 7, 1]` the distance is `2.75` one way and `2.0` the other, and `DTW.medoid`
with this band depends on the order of its input.

| `band:`                   | Meaning                                                                                                     |
| ------------------------- | ----------------------------------------------------------------------------------------------------------- |
| `0.25`                    | default ratio                                                                                               |
| any `Numeric`             | Sakoe–Chiba band with that ratio                                                                            |
| `:sakoe_chiba`            | Sakoe–Chiba band at the default ratio                                                                       |
| `:slanted`                | slanted band at the default ratio                                                                           |
| `:unconstrained` or `nil` | full cost matrix                                                                                            |
| custom                    | any object that responds to `#radius(n, m) -> Integer`, optionally `#bounds(i, n, m) -> [Integer, Integer]` |

Narrowing the band can only raise the accumulated cost, never lower it. `#radius(n, m)` receives
the lengths of the first and second sequence; a radius below `|n − m|`, the minimum at which the
end cell is reachable, is widened to `|n − m|`. `#bounds(i, n, m)`, when defined, takes precedence
and returns the first and last admissible column of row `i`, all 1-based and inclusive. If custom
bounds leave the end cell unreachable, or the accumulated cost is not finite, `align` returns
`DTW::Alignment::UNDEFINED`.

```ruby
DTW::Bands::SakoeChiba.new(ratio: 0.25).radius(40, 140)                      # => 101
DTW::Bands::Slanted.new(ratio: 0.25).radius(40, 140)                         # => 35
```

### Statistics and resampling

```ruby
DTW::Statistics.median([5.0, 1.0, 3.0])                                      # => 3.0
DTW::Statistics.robust_sigma([10.0, 11.0, 12.0, 13.0, 1000.0])               # => 1.4826
DTW::Statistics.standard_deviation([2.0, 4.0, 4.0, 4.0, 5.0])                # => 1.0954451150103321

DTW::Resampler.call([[0.0], [10.0]], 3)                                      # => [[0.0], [5.0], [10.0]]
DTW::Resampler.call([0.0, 10.0], 3)                                          # => [0.0, 5.0, 10.0]
```

`median` and `mean` return `nil` for an empty array; `robust_sigma` and `standard_deviation`
(Bessel-corrected) return `0.0` for fewer than two values. Where an estimator is expected
(`aggregator:`, `dispersion:`), the names `:median`, `:mean`, `:robust_sigma` and
`:standard_deviation` are accepted.

`robust_sigma` returns 1.4826 × MAD, a robust estimate of the standard deviation; the raw median
absolute deviation is `robust_sigma / 1.4826`. `median_absolute_deviation` and the estimator keys
`:median_absolute_deviation` and `:mad` are deprecated aliases that return the same scaled value
throughout 1.x. They warn only when deprecation warnings are enabled (`Warning[:deprecated] = true`
or `ruby -W:deprecated`).

`DTW::Resampler.call(sequence, length)` resamples linearly to `length` frames, keeping the first
and last frame; a scalar sequence comes back scalar.

### Errors

| Error                         | Raised when                                                                                                |
| ----------------------------- | ---------------------------------------------------------------------------------------------------------- |
| `DTW::InvalidSequenceError`   | a sequence is not an Array, holds a value that is not a finite number, or mixes scalars with vector frames |
| `DTW::DimensionMismatchError` | two frames compared have different dimensions                                                              |
| `DTW::EmptyInputError`        | `medoid` or `barycenter` receives no non-empty sequence                                                    |
| `DTW::UnknownStrategyError`   | a metric, band or estimator name is unknown                                                                |
| `ArgumentError`               | a band ratio, `iterations` or `tolerance` is negative; `length` or `sample_size` is not positive           |

The `DTW::` errors inherit from `DTW::Error`.

### In practice

[taiwancards](https://github.com/taiwancards/taiwancards) teaches Taiwanese Mandarin and scores
learner recordings against native templates. It uses this library at two stages.

**Template construction, offline.** For every syllable-and-tone key, the corpus pipeline gathers
recordings from many speakers and resamples each to a fixed length: 12 MFCC frames of 13
coefficients and a 16-point F0 contour. `DTW.barycenter` aligns each set to a prototype of that
length and returns the per-frame dispersion that becomes the tolerance band. The warping path
absorbs the timing differences inside the syllable that fixed-length resampling leaves.

**Scoring, online.** A learner utterance is reduced to the same 12 × 13 MFCC matrix. `DTW.distance`
to the prototype center gives the timbre score, and the stored dispersion turns that distance into
a z-score, so syllables that vary naturally do not raise false alarms.

Field recordings contain clipped, truncated and mislabeled tokens. Median aggregation keeps such a
minority from dragging the prototype away from the articulation target.

Speech is one case of the general problem. Gesture traces, biosignals, machine cycles and pen
trajectories are numeric sequences produced at varying speed and pose the same alignment and
prototyping problem.

### Complexity

| Operation                | Time                     | Memory         |
| ------------------------ | ------------------------ | -------------- |
| Unconstrained alignment  | O(n·m·D)                 | O(n·m)         |
| Banded alignment         | O(r·max(n, m)·D)         | O(n·m)         |
| Medoid over k sequences  | O(min(k, s)²) alignments | O(min(k, s))   |
| Barycenter, I iterations | O((I + 1)·k·n·m·D)       | O(n·m + L·D·k) |

`n` and `m` are sequence lengths, `D` the frame dimension, `r` the band radius, `s` the medoid
sample size, `L` the prototype length.

### Design

Strategies are injected, never hard-coded: the local distance (`DTW::Metrics`), the global
constraint (`DTW::Bands`), the aggregator and the dispersion estimator (`DTW::Statistics`).
`DTW::Aligner`, `DTW::Medoid` and `DTW::BarycenterAveraging` are immutable and reusable; build them
once when aligning many pairs.

```ruby
aligner = DTW::Aligner.new(metric: :cosine, band: 0.1)
averaging = DTW::BarycenterAveraging.new(aligner: aligner, aggregator: :mean, iterations: 10)

averaging.call(observations, length: 32)
```

`DTW::Alignment`, `DTW::Barycenter` and `DTW::Sample` are `Data` value objects: frozen, compared by
value, copied with `#with`.

Developed and maintained in Taipei, Taiwan by Den Patin 丁丹旭 (<hi@dpat.in>), independent researcher, linguist and software engineer.

### License

MIT — see [LICENSE](LICENSE).

## 中文

兩條序列一個點一個點直接比，前提是長度一樣、時間也對得上。可是同一個過程重複觀察好幾次，這兩個前提
通常都不成立：同一個音節唸兩次、同一個手勢做兩次、機器的同一個循環跑兩次，總長度不一樣，中間哪裡快
哪裡慢也不一樣。DTW 會找出兩條序列之間成本最低、單調又連續的對齊方式，讓任何一邊都可以局部拉長或壓縮。
DBA 再利用這些對齊結果，把很多條長度不一的觀測平均成一條原型序列。

### 安裝

需要 Ruby 3.4 以上。

```ruby
gem "dtwrb"
```

```ruby
require "dtwrb"
```

所有功能都在 `DTW` 模組底下。

### 序列

序列就是一個陣列，每個元素是一個時間點（frame）的值：可以是純量（`[0.0, 1.0, ...]`），也可以是
多維向量（`[[0.0, 9.0], [1.0, 8.0], ...]`）。純量序列會當成每個時間點只有一維來算，結果也會是純量。
互相比較的時間點維度要一樣。每個值都要是有限的數字；遇到 NaN、±Infinity、不是數字的值，或是同一條
序列裡純量跟向量混在一起，會丟出 `DTW::InvalidSequenceError`。

### 對齊

累積成本用標準的遞迴式，步進模式是對稱的 `{(1,1), (1,0), (0,1)}`：

```text
D(i, j) = d(a_i, b_j) + min{ D(i-1, j), D(i, j-1), D(i-1, j-1) }
```

`d` 是兩個時間點之間的局部距離。

```ruby
a = [0.0, 1.0, 2.0, 3.0, 4.0]
b = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]

DTW.distance(a, b)
# => 0.0

DTW.align(a, b).path
# => [[0, 0], [0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [4, 6]]
```

`b` 就是把 `a` 的第一個跟最後一個值各多重複一次。兩條長度不一樣，沒辦法逐點比較；DTW 算出來的距離是
0，還附上可以看出這一點的對齊路徑。

`DTW.align` 回傳 `DTW::Alignment`：

| 方法         | 內容                                                                          |
| ------------ | ----------------------------------------------------------------------------- |
| `path`       | 從 `[0, 0]` 到 `[n − 1, m − 1]` 的索引對 `[i, j]`，從 0 開始算；`to_a` 也一樣 |
| `cost`       | `D(n, m)`                                                                     |
| `steps`      | 路徑經過幾格                                                                  |
| `distance`   | `cost / steps`，路徑比較長的不會因為加總的項比較多而吃虧                      |
| `undefined?` | 找不到對齊的時候是 true                                                       |

`DTW.distance(a, b)` 就是 `DTW.align(a, b).distance`。任何一邊是空序列，或是找不到成本有限的路徑
（見[全域限制](#全域限制)），會回傳 `DTW::Alignment::UNDEFINED`：路徑是空的，`cost` 跟 `distance`
都是無限大。

### 重心平均（DBA）

`DTW.barycenter` 實作的是 DBA（Petitjean、Ketterlin 跟 Gançarski，2011）：

1. 先取樣本的 medoid，重新取樣到指定長度，當作一開始的原型；
2. 把每條觀測序列跟原型對齊；
3. 原型的每個時間點、每個維度，把對齊路徑對應到這裡的觀測值彙整起來；
4. 第 2、3 步最多重複 `iterations` 次；如果某一輪更新量的平均絕對值小於 `tolerance`，就提早停下來。

預設的彙整方式是中位數，不是原始論文用的算術平均。中位數的崩潰點是 50%，所以少數壞掉的觀測拉不動原型。
離散程度是每個時間點、每個維度各算一個，用的是 `DTW::Statistics.robust_sigma`：中位數絕對偏差（MAD）
乘上 1.4826，在常態分布下是標準差 σ 的一致估計量。

```ruby
observations = [
  [0.0, 1.0, 2.1, 3.0, 4.0],
  [0.0, 0.0, 1.2, 2.0, 3.1, 4.0],
  [0.0, 0.9, 2.0, 2.0, 2.9, 4.2],
  [0.1, 1.1, 2.0, 3.2, 4.0]
]

prototype = DTW.barycenter(observations, length: 5)

prototype.center                             # => [0.0, 1.05, 2.0, 3.05, 4.0]
prototype.dispersion.map { |s| s.round(3) }  # => [0.0, 0.148, 0.0, 0.148, 0.0]
prototype.count                              # => 4
prototype.length                             # => 5
```

| 參數               | 預設                         | 說明                                                            |
| ------------------ | ---------------------------- | --------------------------------------------------------------- |
| `length:`          | 輸入序列的平均長度，四捨五入 | 原型有幾個時間點                                                |
| `aggregator:`      | `:median`                    | `:median`、`:mean`，或任何有 `#call(values) -> Float` 的物件    |
| `dispersion:`      | `:robust_sigma`              | `:robust_sigma`、`:standard_deviation`，或任何有 `#call` 的物件 |
| `iterations:`      | `4`                          | 最多修正幾輪                                                    |
| `tolerance:`       | `1e-4`                       | 一輪的平均絕對更新量小於這個值，就提早停                        |
| `sample_size:`     | `12`                         | 挑 medoid 時最多看幾條候選，見下面的 Medoid                     |
| `metric:`、`band:` | `:euclidean`、`0.25`         | 跟 `DTW.align` 一樣                                             |

回傳的是 `DTW::Barycenter`，有 `center`、`dispersion`（形狀跟 `center` 一樣）、`count`（非空輸入序列
的條數）、`length`、`dimension` 跟 `scalar?`。輸入裡的 `nil` 跟空陣列會直接跳過；跳過以後一條都不剩，
就丟出 `DTW::EmptyInputError`。

想用原始論文的平均數版本，加一個參數就好：

```ruby
DTW.barycenter(observations, length: 5, aggregator: :mean).center
# => [0.02, 1.05, 2.02, 3.05, 4.05]
```

### Medoid

medoid 是樣本裡跟其他所有序列的 DTW 距離加起來最小的那一條：它是最中心的真實序列，不是算出來的合成
序列。精確地挑要做 O(k²) 次對齊，所以候選只取大小為 `sample_size`（預設 12）的均勻子樣本。挑出來的
結果是固定的，整個函式庫完全沒有用到亂數。

```ruby
DTW.medoid(observations)
# => [0.0, 0.0, 1.2, 2.0, 3.1, 4.0]
```

### 局部距離

任何有 `#call(frame_a, frame_b) -> Float` 的物件都可以用。傳進去的時間點一定是陣列，純量序列也一樣。

| 名稱         | 定義                   | 說明                         |
| ------------ | ---------------------- | ---------------------------- |
| `:euclidean` | L²                     | 預設                         |
| `:manhattan` | L¹                     | 比較不會被單一維度的偏差帶走 |
| `:chebyshev` | L∞                     | 只看偏差最大的那一維         |
| `:cosine`    | 1 − cos θ，範圍 [0, 2] | 不受大小影響，只比方向       |

```ruby
DTW.distance(a, b, metric: :manhattan)
DTW.distance(a, b, metric: ->(x, y) { (x.first - y.first).abs })
```

### 全域限制

Sakoe–Chiba 帶（Sakoe 跟 Chiba，1978）把對齊限制在 `|i − j| ≤ r` 的格子裡。這樣可以限制扭曲的程度，
成本矩陣也只要算對角線附近的一條帶子：

```text
r = max( ⌈ratio · max(n, m)⌉, |n − m| + 1 )
```

第二項保證至少有一條路徑走得通。但這也代表兩條序列長度差很多的時候，帶子就限制不了什麼：
`n = 40, m = 140` 時，不管 ratio 給多少，半徑至少都是 101，因為帶子要從主對角線一路延伸到另一個角落。

斜帶（slanted band）沿著整個矩形的對角線走，不是沿著主對角線，所以不管兩條序列長度比例多少，半徑的
意思都不變：

```text
center(i) = 1 + (i − 1) · (m − 1) / (n − 1),   |j − center(i)| ≤ r
r         = max( ⌈ratio · max(n, m)⌉, ⌈½ · (m − 1) / (n − 1)⌉, 1 )
```

第二項是對角線半步的寬度，比這個窄的話，相鄰兩列就接不起來，也就沒有路徑。同樣是 `40 × 140`，ratio
`0.25` 得到的是 `r = 35`，不是 `101`。

斜帶是不對稱的：第一條序列當列，半徑沿著第二條序列量，所以 `n ≠ m` 時把兩個參數對調，允許的格子就不
一樣。像 `[6, 6, 0]` 跟 `[9, 8, 4, 7, 0, 0, 7, 1]`，一個方向的距離是 `2.75`，反過來是 `2.0`；用這種帶子
的時候，`DTW.medoid` 的結果也會跟輸入的順序有關。

| `band:`                   | 意思                                                                                            |
| ------------------------- | ----------------------------------------------------------------------------------------------- |
| `0.25`                    | 預設的 ratio                                                                                    |
| 任何 `Numeric`            | 用這個 ratio 的 Sakoe–Chiba 帶                                                                  |
| `:sakoe_chiba`            | 預設 ratio 的 Sakoe–Chiba 帶                                                                    |
| `:slanted`                | 預設 ratio 的斜帶                                                                               |
| `:unconstrained` 或 `nil` | 整個成本矩陣都算                                                                                |
| 自訂                      | 任何有 `#radius(n, m) -> Integer` 的物件，也可以再加上 `#bounds(i, n, m) -> [Integer, Integer]` |

帶子越窄，累積成本只會變高，不會變低。`#radius(n, m)` 收到的是第一條跟第二條序列的長度；半徑小於
`|n − m|` 的話會自動放寬到 `|n − m|`，這是走得到終點格的最小寬度。有定義 `#bounds(i, n, m)` 的話會
優先用它，回傳第 `i` 列允許的第一欄跟最後一欄，全部從 1 開始算，包含兩端。如果自訂的範圍讓終點格走
不到，或是累積成本不是有限值，`align` 會回傳 `DTW::Alignment::UNDEFINED`。

```ruby
DTW::Bands::SakoeChiba.new(ratio: 0.25).radius(40, 140)                      # => 101
DTW::Bands::Slanted.new(ratio: 0.25).radius(40, 140)                         # => 35
```

### 統計跟重新取樣

```ruby
DTW::Statistics.median([5.0, 1.0, 3.0])                                      # => 3.0
DTW::Statistics.robust_sigma([10.0, 11.0, 12.0, 13.0, 1000.0])               # => 1.4826
DTW::Statistics.standard_deviation([2.0, 4.0, 4.0, 4.0, 5.0])                # => 1.0954451150103321

DTW::Resampler.call([[0.0], [10.0]], 3)                                      # => [[0.0], [5.0], [10.0]]
DTW::Resampler.call([0.0, 10.0], 3)                                          # => [0.0, 5.0, 10.0]
```

`median` 跟 `mean` 遇到空陣列回傳 `nil`；`robust_sigma` 跟 `standard_deviation`（除以 n − 1 的樣本
標準差）在值不到兩個時回傳 `0.0`。需要估計量的地方（`aggregator:`、`dispersion:`）可以直接寫
`:median`、`:mean`、`:robust_sigma`、`:standard_deviation` 這幾個名稱。

`robust_sigma` 回傳的是 1.4826 × MAD，也就是標準差的穩健估計；要原本的中位數絕對偏差，就用
`robust_sigma / 1.4826`。`median_absolute_deviation` 跟估計量名稱 `:median_absolute_deviation`、
`:mad` 是已經棄用的別名，在整個 1.x 都回傳一樣、乘過 1.4826 的值。只有打開棄用警告
（`Warning[:deprecated] = true` 或 `ruby -W:deprecated`）的時候才會出現警告。

`DTW::Resampler.call(sequence, length)` 用線性內插把序列重新取樣成 `length` 個時間點，頭尾兩點不變；
純量序列進去，出來也是純量序列。

### 錯誤

| 錯誤                          | 什麼時候會丟出                                                                        |
| ----------------------------- | ------------------------------------------------------------------------------------- |
| `DTW::InvalidSequenceError`   | 序列不是陣列、裡面有不是有限數字的值，或是純量跟向量混在一起                          |
| `DTW::DimensionMismatchError` | 拿來比較的兩個時間點維度不同                                                          |
| `DTW::EmptyInputError`        | `medoid` 或 `barycenter` 拿到的序列全是空的                                           |
| `DTW::UnknownStrategyError`   | 不認得的距離、帶子或估計量名稱                                                        |
| `ArgumentError`               | band 的 ratio、`iterations` 或 `tolerance` 是負的；`length` 或 `sample_size` 不是正數 |

`DTW::` 開頭的錯誤都繼承 `DTW::Error`。

### 實際應用

[taiwancards](https://github.com/taiwancards/taiwancards) 是教臺灣華語的網站，會拿學習者的錄音跟母語者
的範本比對、打分數。這個函式庫用在兩個地方。

**離線建立範本。** 每一個「音節加聲調」，語料處理流程都會收集很多不同說話者的錄音，每段重新取樣成固定
長度：12 個 MFCC 音框、每框 13 個係數，再加上 16 點的基頻（F0）曲線。`DTW.barycenter` 把每一組錄音
對齊成這個長度的原型，同時回傳每個音框的離散程度，拿來當容許範圍。固定長度的重新取樣處理不掉音節內部
的快慢差異，這部分就交給對齊路徑吸收。

**線上評分。** 學習者的發音也轉成一樣的 12 × 13 MFCC 矩陣。跟原型中心的 `DTW.distance` 就是音色分數，
再用存下來的離散程度把距離換成 z 分數，這樣本來就比較多變的音節不會一直誤報。

實際收來的錄音難免有破音、被截斷或標錯的片段。用中位數彙整，這些少數的壞資料就拉不走原型。

語音只是其中一種情況。手勢軌跡、生理訊號、機器循環、筆跡這些快慢不一的數值序列，也都有一樣的對齊跟
找原型的問題。

### 複雜度

時間跟記憶體的複雜度列在英文段落的[表格](#complexity)。要注意的是：有帶狀限制時，計算時間跟帶子的寬度
成正比，但成本矩陣還是會整個配置出來，記憶體一樣是 O(n·m)。

### 設計

可以替換的部分都是用參數傳進去的，不寫死在程式裡：局部距離（`DTW::Metrics`）、全域限制（`DTW::Bands`）、
彙整方式跟離散程度的估計量（`DTW::Statistics`）。`DTW::Aligner`、`DTW::Medoid` 跟
`DTW::BarycenterAveraging` 都是不可變的物件，可以重複使用；要對齊很多組序列時，建一次就好。

```ruby
aligner = DTW::Aligner.new(metric: :cosine, band: 0.1)
averaging = DTW::BarycenterAveraging.new(aligner: aligner, aggregator: :mean, iterations: 10)

averaging.call(observations, length: 32)
```

`DTW::Alignment`、`DTW::Barycenter` 跟 `DTW::Sample` 都是 `Data` 值物件：已經凍結、用值來比較，要改就用
`#with` 複製一份。

由 Den Patin 丁丹旭（<hi@dpat.in>）在臺灣臺北開發與維護。獨立研究者，做語言學跟軟體工程。

### 授權條款

MIT，詳見 [LICENSE](LICENSE)。
