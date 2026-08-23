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

      def bounds(row, rows, columns)
        width = radius(rows, columns)
        [row - width, row + width]
      end
    end

    # The band follows the diagonal of the rectangle, so the radius keeps constraining
    # the path when the two sequences differ in length.
    Slanted = Data.define(:ratio) do
      def initialize(ratio:)
        width = Float(ratio)
        raise ArgumentError, "band ratio must be non-negative, got #{width}" if width.negative?

        super(ratio: width)
      end

      def radius(rows, columns)
        [(ratio * [rows, columns].max).ceil, reachable(rows, columns)].max
      end

      def bounds(row, rows, columns)
        return [1, columns] if rows < 2 || columns < 2

        width = radius(rows, columns)
        centre = 1.0 + ((row - 1) * (columns - 1).fdiv(rows - 1))
        [(centre - width).ceil, (centre + width).floor]
      end

      # Half a step of the diagonal, below which consecutive rows no longer overlap.
      def reachable(rows, columns)
        return 1 if rows < 2 || columns < 2

        [((columns - 1).fdiv(rows - 1) / 2).ceil, 1].max
      end
    end

    module Unconstrained
      def self.radius(length_a, length_b) = [length_a, length_b].max

      def self.bounds(_row, _rows, columns) = [1, columns]
    end

    # Admits warping of up to a quarter of the longer sequence, the usual setting for speech.
    DEFAULT_RATIO = 0.25

    DEFAULT = SakoeChiba.new(ratio: DEFAULT_RATIO)

    SLANTED = Slanted.new(ratio: DEFAULT_RATIO)

    module_function

    def resolve(band)
      case band
      when Numeric
        SakoeChiba.new(ratio: band)
      when nil, :unconstrained
        Unconstrained
      when :sakoe_chiba
        DEFAULT
      when :slanted
        SLANTED
      else
        return band if band.respond_to?(:radius)

        raise(
          UnknownStrategyError,
          "unknown band #{band.inspect}: expected a numeric Sakoe-Chiba ratio, :sakoe_chiba, " \
            ":slanted, :unconstrained or an object responding to #radius"
        )
      end
    end
  end
end
