# frozen_string_literal: true

module DTW
  Alignment = Data.define(:path, :cost) do
    def steps = path.length

    def distance = steps.zero? ? cost : cost / steps

    def undefined? = path.empty?

    def to_a = path
  end

  Alignment::UNDEFINED = Alignment.new(path: [].freeze, cost: Float::INFINITY)
end
