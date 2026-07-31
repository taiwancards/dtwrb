# frozen_string_literal: true

module DTW
  class BarycenterAveraging
    # DBA converges within a few refinement passes; further passes rarely move the prototype.
    DEFAULT_ITERATIONS = 4

    # Mean absolute update per coordinate below which the prototype counts as settled.
    DEFAULT_TOLERANCE = 1e-4

    attr_reader :aligner, :iterations, :tolerance

    def initialize(
      aligner: Aligner.new,
      aggregator: :median,
      dispersion: :median_absolute_deviation,
      iterations: DEFAULT_ITERATIONS,
      tolerance: DEFAULT_TOLERANCE,
      sample_size: Medoid::DEFAULT_SAMPLE_SIZE
    )
      @aligner = aligner
      @aggregator = Statistics.resolve(aggregator)
      @dispersion = Statistics.resolve(dispersion)
      @iterations = Integer(iterations)
      @tolerance = Float(tolerance)
      @medoid = Medoid.new(aligner: aligner, sample_size: sample_size)

      raise ArgumentError, "iterations must be non-negative, got #{@iterations}" if @iterations.negative?
      raise ArgumentError, "tolerance must be non-negative, got #{@tolerance}" if @tolerance.negative?

      freeze
    end

    def call(sequences, length: nil)
      sample = Sample.of(sequences)
      width = Integer(length || sample.mean_length)
      raise ArgumentError, "barycenter length must be positive, got #{width}" unless width.positive?

      center = refine(Resampler.call(@medoid.call(sample.sequences), width), sample)
      spread = summarize(associate(center, sample), @dispersion) { 0.0 }

      build(center, spread, sample)
    end

    private

    def refine(center, sample)
      @iterations.times do
        updated = summarize(associate(center, sample), @aggregator) { |index, axis| center[index][axis] }
        settled = converged?(center, updated)
        center = updated
        break if settled
      end

      center
    end

    def associate(center, sample)
      dimension = sample.dimension
      associations = Array.new(center.length) { Array.new(dimension) { [] } }

      sample.sequences.each do |frames|
        @aligner.align(center, frames).path.each do |center_index, frame_index|
          frame = frames[frame_index]
          axis = 0
          while axis < dimension
            associations[center_index][axis] << frame[axis]
            axis += 1
          end
        end
      end

      associations
    end

    def summarize(associations, estimator)
      associations.each_with_index.map do |axes, index|
        axes.each_with_index.map do |values, axis|
          values.empty? ? yield(index, axis) : estimator.call(values)
        end
      end
    end

    def converged?(previous, current)
      total = 0.0
      previous.each_with_index do |frame, index|
        frame.each_with_index { |value, axis| total += (value - current[index][axis]).abs }
      end

      (total / (previous.length * previous.first.length)) < @tolerance
    end

    def build(center, spread, sample)
      return Barycenter.new(center: center, dispersion: spread, count: sample.count) unless sample.scalar?

      Barycenter.new(
        center: Sequence.scalarize(center),
        dispersion: Sequence.scalarize(spread),
        count: sample.count
      )
    end
  end
end
