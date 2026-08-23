# Changelog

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
