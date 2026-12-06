# frozen_string_literal: true

module DTW
  module Statistics
    # 1 / Phi^-1(3/4). Scaling the median absolute deviation by it makes the
    # statistic a consistent estimator of sigma for normally distributed data.
    NORMAL_CONSISTENCY_SCALE = 1.4826

    MEDIAN_ABSOLUTE_DEVIATION_NOTICE = "DTW::Statistics.median_absolute_deviation is deprecated: it returns 1.4826 * MAD, " \
      "the same value as DTW::Statistics.robust_sigma; the raw MAD is robust_sigma / 1.4826"

    DEPRECATED_ESTIMATORS = {
      median_absolute_deviation: "estimator :median_absolute_deviation is deprecated, use :robust_sigma (same value)",
      mad: "estimator :mad is deprecated, use :robust_sigma (same value)"
    }.freeze

    private_constant :MEDIAN_ABSOLUTE_DEVIATION_NOTICE, :DEPRECATED_ESTIMATORS

    module_function

    def median(values)
      return nil if values.empty?

      sorted = values.sort
      middle = sorted.length / 2
      sorted.length.odd? ? sorted[middle].to_f : 0.5 * (sorted[middle - 1] + sorted[middle])
    end

    def mean(values)
      return nil if values.empty?

      values.sum(0.0) / values.length
    end

    def robust_sigma(values)
      return 0.0 if values.length < 2

      center = median(values)
      NORMAL_CONSISTENCY_SCALE * median(values.map { |value| (value - center).abs })
    end

    def median_absolute_deviation(values)
      warn(MEDIAN_ABSOLUTE_DEVIATION_NOTICE, category: :deprecated, uplevel: 1) if Warning[:deprecated]
      robust_sigma(values)
    end

    def standard_deviation(values)
      return 0.0 if values.length < 2

      center = mean(values)
      Math.sqrt(values.sum(0.0) { |value| (value - center) ** 2 } / (values.length - 1))
    end

    ESTIMATORS = {
      median: method(:median),
      mean: method(:mean),
      robust_sigma: method(:robust_sigma),
      median_absolute_deviation: method(:robust_sigma),
      mad: method(:robust_sigma),
      standard_deviation: method(:standard_deviation)
    }.freeze

    def resolve(estimator)
      notice = DEPRECATED_ESTIMATORS[estimator]
      warn(notice, category: :deprecated) if notice && Warning[:deprecated]
      Resolver.call(estimator, ESTIMATORS, "estimator")
    end
  end
end
