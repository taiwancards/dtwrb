# frozen_string_literal: true

RSpec.describe "exhaustive search over monotone paths" do
  let(:random) { Random.new(20261213) }

  def band_spec(kind)
    case kind
    when "sakoe_chiba", "slanted"
      {"kind" => kind, "ratio" => [0.0, 0.1, 0.25, 0.5].sample(random: random)}
    when "radius"
      {"kind" => kind, "radius" => random.rand(0..3)}
    else
      {"kind" => kind}
    end
  end

  def sequence(length, dimension, &value)
    frames = Array.new(length) { Array.new(dimension) { value.call } }
    dimension == 1 && random.rand < 0.5 ? frames.map(&:first) : frames
  end

  def aligner(metric, spec) = DTW::Aligner.new(metric: metric, band: Oracle.band(spec))

  %w[unconstrained sakoe_chiba slanted radius itakura].each do |kind|
    describe "under the #{kind} constraint" do
      it "finds the cheapest admissible path for real-valued multivariate sequences" do
        failures = []

        64.times do |index|
          metric = %i[euclidean manhattan chebyshev cosine][index % 4]
          dimension = metric == :cosine ? random.rand(2..3) : random.rand(1..3)
          left = sequence(random.rand(1..8), dimension) { random.rand(-3.0..3.0) }
          right = sequence(random.rand(1..8), dimension) { random.rand(-3.0..3.0) }
          spec = band_spec(kind)
          admissible = Oracle.admissible(spec)
          local = Oracle::LOCAL.fetch(metric)
          expected = Oracle.optimum(left, right, local: local, admissible: admissible)
          alignment = aligner(metric, spec).align(left, right)

          if expected.nil?
            failures << [left, right, spec, :defined] unless alignment.undefined?
            next
          end

          rows = left.length
          columns = right.length
          outside = alignment.path.reject { |row, column| admissible.call(row, column, rows, columns) }
          walked = Oracle.path_cost(left, right, alignment.path, local)
          tolerance = 1e-12 * [1.0, expected[:cost]].max

          failures << [left, right, spec, :cost] unless (alignment.cost - expected[:cost]).abs <= tolerance
          failures << [left, right, spec, :suboptimal] unless (walked - expected[:cost]).abs <= tolerance
          failures << [left, right, spec, :outside] unless outside.empty?
        end

        expect(failures).to(eq([]))
      end

      it "picks the documented path among equal-cost optima" do
        failures = []

        160.times do |index|
          metric = %i[manhattan chebyshev euclidean][index % 3]
          dimension = metric == :euclidean ? 1 : random.rand(1..3)
          left = sequence(random.rand(1..8), dimension) { random.rand(0..2).to_f }
          right = sequence(random.rand(1..8), dimension) { random.rand(0..2).to_f }
          spec = band_spec(kind)
          expected = Oracle.optimum(
            left,
            right,
            local: Oracle::LOCAL.fetch(metric),
            admissible: Oracle.admissible(spec)
          )
          alignment = aligner(metric, spec).align(left, right)
          actual = alignment.undefined? ? nil : {
            cost: alignment.cost,
            path: alignment.path,
            distance: alignment.distance
          }

          failures << [left, right, spec, actual, expected] unless actual == expected
        end

        expect(failures).to(eq([]))
      end
    end
  end

  it "covers grids of up to seven by seven frames in every direction" do
    left = [0.0, 3.0, 1.0, 2.0, 0.0, 3.0, 1.0]
    right = [1.0, 0.0, 2.0, 3.0, 3.0, 1.0, 0.0]
    expected = Oracle.optimum(
      left,
      right,
      local: Oracle::LOCAL.fetch(:manhattan),
      admissible: Oracle.admissible({"kind" => "unconstrained"})
    )

    expect(DTW.align(left, right, metric: :manhattan, band: :unconstrained).to_h.slice(:path, :cost))
      .to(eq(expected.slice(:path, :cost)))
  end
end
