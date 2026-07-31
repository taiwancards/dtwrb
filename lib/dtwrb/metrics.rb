# frozen_string_literal: true

module DTW
  module Metrics
    module_function

    def assert_conformable!(left, right)
      return if left.length == right.length

      raise(
        DimensionMismatchError,
        "local distance requires equal dimensions, got #{left.length} and #{right.length}"
      )
    end

    module Euclidean
      def self.call(left, right)
        Metrics.assert_conformable!(left, right)

        total = 0.0
        axis = 0
        while axis < left.length
          difference = left[axis] - right[axis]
          total += difference * difference
          axis += 1
        end

        Math.sqrt(total)
      end
    end

    module Manhattan
      def self.call(left, right)
        Metrics.assert_conformable!(left, right)

        total = 0.0
        axis = 0
        while axis < left.length
          total += (left[axis] - right[axis]).abs
          axis += 1
        end

        total
      end
    end

    module Chebyshev
      def self.call(left, right)
        Metrics.assert_conformable!(left, right)

        largest = 0.0
        axis = 0
        while axis < left.length
          difference = (left[axis] - right[axis]).abs
          largest = difference if difference > largest
          axis += 1
        end

        largest.to_f
      end
    end

    module Cosine
      def self.call(left, right)
        Metrics.assert_conformable!(left, right)

        product = 0.0
        left_norm = 0.0
        right_norm = 0.0
        axis = 0
        while axis < left.length
          product += left[axis] * right[axis]
          left_norm += left[axis] * left[axis]
          right_norm += right[axis] * right[axis]
          axis += 1
        end

        return 0.0 if left_norm.zero? && right_norm.zero?
        return 1.0 if left_norm.zero? || right_norm.zero?

        1.0 - (product / Math.sqrt(left_norm * right_norm))
      end
    end

    REGISTRY = {
      euclidean: Euclidean,
      manhattan: Manhattan,
      chebyshev: Chebyshev,
      cosine: Cosine
    }.freeze

    DEFAULT = Euclidean

    def resolve(metric) = Resolver.call(metric, REGISTRY, "metric")
  end
end
