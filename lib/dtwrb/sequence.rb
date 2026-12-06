# frozen_string_literal: true

module DTW
  module Sequence
    module_function

    def usable?(sequence) = sequence.is_a?(Array) && !sequence.empty?

    def scalar?(sequence) = usable?(sequence) && sequence.first.is_a?(Numeric)

    def vectorize(sequence)
      raise InvalidSequenceError, "expected an Array of frames, got #{sequence.class}" unless sequence.is_a?(Array)

      if scalar?(sequence)
        sequence.map do |value|
          assert_finite!(value) unless value.is_a?(Float) && value.finite?
          [value]
        end
      else
        # A NaN or an infinity makes the sum non-finite; overflow and TypeError fall back to the exact check.
        sequence.each { |frame| assert_frame!(frame) unless frame.is_a?(Array) && frame.sum(0.0).finite? }
      end

    rescue TypeError
      sequence.each { |frame| assert_frame!(frame) }
    end

    def assert_frame!(frame)
      raise InvalidSequenceError, "cannot mix scalar values and vector frames in one sequence" unless frame.is_a?(Array)

      frame.each { |value| assert_finite!(value) }
    end

    def assert_finite!(value)
      raise InvalidSequenceError, "cannot mix scalar values and vector frames in one sequence" if value.is_a?(Array)
      return if value.is_a?(Numeric) && value.real? && value.finite?

      raise InvalidSequenceError, "expected a finite number, got #{value.inspect}"
    end

    def scalarize(frames) = frames.map(&:first)

    def compact(sequences)
      usable = Array(sequences).select { |sequence| usable?(sequence) }
      raise EmptyInputError, "expected at least one non-empty sequence, got none" if usable.empty?

      usable
    end

    def dimension_of(frames)
      frame = frames.first
      raise InvalidSequenceError, "expected a vector frame, got #{frame.class}" unless frame.is_a?(Array)

      frame.length
    end

    def assert_uniform_dimension!(collection)
      dimension = dimension_of(collection.first)

      collection.each do |frames|
        frames.each do |frame|
          next if frame.is_a?(Array) && frame.length == dimension

          raise DimensionMismatchError, "all frames must share dimension #{dimension}, got #{frame.inspect}"
        end
      end

      dimension
    end
  end
end
