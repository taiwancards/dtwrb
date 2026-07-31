# frozen_string_literal: true

module DTW
  class Medoid
    # Exact selection costs O(k^2) alignments, so candidates are capped at a uniform subsample.
    DEFAULT_SAMPLE_SIZE = 12

    attr_reader :aligner, :sample_size

    def initialize(aligner: Aligner.new, sample_size: DEFAULT_SAMPLE_SIZE)
      @aligner = aligner
      @sample_size = Integer(sample_size)
      raise ArgumentError, "sample size must be positive, got #{@sample_size}" unless @sample_size.positive?

      freeze
    end

    def call(sequences)
      candidates = subsample(Sequence.compact(sequences))
      costs = accumulated_costs(candidates)

      candidates[costs.index(costs.min)]
    end

    private

    def subsample(candidates)
      return candidates if candidates.length <= @sample_size

      count = candidates.length
      Array.new(@sample_size) { |index| candidates[index * count / @sample_size] }
    end

    def accumulated_costs(candidates)
      costs = Array.new(candidates.length, 0.0)

      candidates.each_with_index do |candidate, index|
        ((index + 1)...candidates.length).each do |other|
          separation = @aligner.distance(candidate, candidates[other])
          costs[index] += separation
          costs[other] += separation
        end
      end

      costs
    end
  end
end
