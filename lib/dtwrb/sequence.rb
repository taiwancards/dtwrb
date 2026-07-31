# frozen_string_literal: true

module DTW
  module Sequence
    module_function

    def usable?(sequence) = sequence.is_a?(Array) && !sequence.empty?

    def scalar?(sequence) = usable?(sequence) && sequence.first.is_a?(Numeric)

    def vectorize(sequence)
      raise InvalidSequenceError, "expected an Array of frames, got #{sequence.class}" unless sequence.is_a?(Array)

      scalar?(sequence) ? sequence.map { |value| [value] } : sequence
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
