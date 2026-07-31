# Changelog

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
