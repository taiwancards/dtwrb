# frozen_string_literal: true

module DTW
  Sample = Data.define(:sequences, :dimension, :scalar) do
    def self.of(sequences)
      usable = Sequence.compact(sequences)
      collection = usable.map { |sequence| Sequence.vectorize(sequence) }

      new(
        sequences: collection,
        dimension: Sequence.assert_uniform_dimension!(collection),
        scalar: usable.all? { |sequence| Sequence.scalar?(sequence) }
      )
    end

    def count = sequences.length

    def scalar? = scalar

    def mean_length = [(sequences.sum(&:length).to_f / count).round, 1].max
  end
end
