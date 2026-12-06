# Changelog

## 1.2.0 — 2026-12-06

- `DTW::Statistics.robust_sigma` and the estimator key `:robust_sigma`: 1.4826 × MAD, a robust
  estimate of the standard deviation. The raw MAD is `robust_sigma / 1.4826`. It is the new default
  `dispersion:` of `DTW::BarycenterAveraging`, with values identical to 1.1.0.
- Deprecated `DTW::Statistics.median_absolute_deviation` and the estimator keys
  `:median_absolute_deviation` and `:mad`. They return the same scaled value as `robust_sigma` for
  the whole 1.x line and warn under `Warning[:deprecated]`; the name suggested the raw MAD.
- `DTW::Aligner#align` returns `DTW::Alignment::UNDEFINED` when the accumulated end cost is not
  finite. A custom band could leave the end cell unreachable, which returned cost `Infinity` with a
  non-empty path and `undefined?` false. A custom band with only `#radius` is widened to `|n − m|`
  when its radius is smaller. Built-in bands are unchanged.
- `DTW::Sequence.vectorize`, and with it `DTW::Sample.of`, raises `DTW::InvalidSequenceError` for
  NaN, ±Infinity, complex and non-numeric values, and sequences that mix scalars with vector
  frames. These previously produced a NaN cost with a truncated path, an `ArgumentError` from the
  median, or a `TypeError`. The check adds about 1 µs per `DTW.distance` call on 12 × 13 sequences
  under YJIT (23.3 → 24.4 µs).
- `DTW::Resampler.call` accepts scalar sequences and returns a scalar sequence; it raised
  `NoMethodError` before.
- README: the slanted band is asymmetric for unequal lengths; DBA runs at most `iterations` passes
  and may stop earlier.
- Requires Ruby 3.4 or later.
- Relicensed from WTFPL to MIT.
- `CITATION.cff`.

## 1.1.0 — 2026-08-22

- `DTW::Bands::Slanted`: a global constraint that follows the diagonal of the rectangle, so the
  radius keeps constraining the path when the sequences differ in length. The literal Sakoe–Chiba
  band widens to `|n − m| + 1` in that case and stops bounding the warping; on a `40 × 140` pair a
  ratio of `0.25` asks for 35 cells either side but gets 101. Reachable as `:slanted`.
- Bands may now expose `#bounds(i, n, m) -> [Integer, Integer]` for per-row limits. `#radius` alone
  is still enough, and `DTW::Bands::SakoeChiba` is unchanged.

## 1.0.0 — 2026-08-01

Initial public release.

- DTW alignment with the Sakoe–Chiba band constraint (`DTW::Aligner`, `DTW::Bands`)
- Local distances: Euclidean, Manhattan, Chebyshev, cosine (`DTW::Metrics`)
- DTW Barycenter Averaging with median or mean aggregation (`DTW::BarycenterAveraging`)
- Approximate medoid selection over a uniform subsample (`DTW::Medoid`)
- Linear resampling of frame sequences (`DTW::Resampler`)
- Median, mean, MAD, and Bessel-corrected standard deviation (`DTW::Statistics`)
- Scalar and multivariate sequences accepted interchangeably (`DTW::Sequence`, `DTW::Sample`)
- RBS signatures under `sig/`
