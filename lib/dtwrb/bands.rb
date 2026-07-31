# frozen_string_literal: true

module DTW
  module Bands
    SakoeChiba = Data.define(:ratio) do
      def initialize(ratio:)
        width = Float(ratio)
        raise ArgumentError, "band ratio must be non-negative, got #{width}" if width.negative?

        super(ratio: width)
      end

      # The |n - m| + 1 term keeps at least one path feasible when the lengths differ widely.
      def radius(length_a, length_b)
        [(ratio * [length_a, length_b].max).ceil, (length_a - length_b).abs + 1].max
      end
    end

    module Unconstrained
      def self.radius(length_a, length_b) = [length_a, length_b].max
    end

    # Admits warping of up to a quarter of the longer sequence, the usual setting for speech.
    DEFAULT_RATIO = 0.25

    DEFAULT = SakoeChiba.new(ratio: DEFAULT_RATIO)

    module_function

    def resolve(band)
      case band
      when Numeric
        SakoeChiba.new(ratio: band)
      when nil, :unconstrained
        Unconstrained
      when :sakoe_chiba
        DEFAULT
      else
        return band if band.respond_to?(:radius)

        raise(
          UnknownStrategyError,
          "unknown band #{band.inspect}: expected a numeric Sakoe-Chiba ratio, :sakoe_chiba, " \
            ":unconstrained or an object responding to #radius"
        )
      end
    end
  end
end
