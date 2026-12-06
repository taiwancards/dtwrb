# frozen_string_literal: true

module DTW
  module Resampler
    module_function

    def call(frames, length)
      raise ArgumentError, "resample length must be positive, got #{length}" unless length.positive?
      return [] if frames.empty?
      return Sequence.scalarize(call(Sequence.vectorize(frames), length)) if Sequence.scalar?(frames)
      return Array.new(length) { frames.first.map(&:to_f) } if frames.length == 1 || length == 1

      last = frames.length - 1

      Array.new(length) do |index|
        position = index.to_f * last / (length - 1)
        lower = position.floor
        upper = [lower + 1, last].min
        interpolate(frames[lower], frames[upper], position - lower)
      end
    end

    def interpolate(from, to, fraction)
      Array.new(from.length) { |axis| (from[axis] * (1.0 - fraction)) + (to[axis] * fraction) }
    end
  end
end
