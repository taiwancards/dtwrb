# frozen_string_literal: true

module DTW
  module Statistics
    # 1 / Phi^-1(3/4). Scaling the median absolute deviation by it makes the
    # statistic a consistent estimator of sigma for normally distributed data.
    NORMAL_CONSISTENCY_SCALE = 1.4826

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

    def median_absolute_deviation(values)
      return 0.0 if values.length < 2

      center = median(values)
      NORMAL_CONSISTENCY_SCALE * median(values.map { |value| (value - center).abs })
    end

    def standard_deviation(values)
      return 0.0 if values.length < 2

      center = mean(values)
      Math.sqrt(values.sum(0.0) { |value| (value - center) ** 2 } / (values.length - 1))
    end

    ESTIMATORS = {
      median: method(:median),
      mean: method(:mean),
      median_absolute_deviation: method(:median_absolute_deviation),
      mad: method(:median_absolute_deviation),
      standard_deviation: method(:standard_deviation)
    }.freeze

    def resolve(estimator) = Resolver.call(estimator, ESTIMATORS, "estimator")
  end
end
