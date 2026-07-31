# frozen_string_literal: true

module DTW
  Barycenter = Data.define(:center, :dispersion, :count) do
    def length = center.length

    def dimension
      frame = center.first
      frame.is_a?(Array) ? frame.length : 1
    end

    def scalar? = !center.first.is_a?(Array)
  end
end
