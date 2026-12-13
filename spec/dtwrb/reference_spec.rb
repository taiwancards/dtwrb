# frozen_string_literal: true

RSpec.describe "agreement with dtw-python" do
  def relative_error(actual, expected) = (actual - expected).abs / [1.0, expected.abs].max

  def disagreements(cases, kind)
    cases.flat_map do |example|
      example.fetch("results").select { |result| result.dig("band", "kind") == kind }.filter_map do |result|
        aligner = DTW::Aligner.new(metric: example.fetch("metric").to_sym, band: Oracle.band(result.fetch("band")))
        alignment = aligner.align(example.fetch("a"), example.fetch("b"))
        expected = [result.fetch("cost"), result.fetch("distance"), result.fetch("path")]

        if expected.first.nil?
          next if alignment.undefined?

          next [example, result.fetch("band"), :defined]
        end

        next [example, result.fetch("band"), :undefined] if alignment.undefined?
        next [example, result.fetch("band"), :cost] if relative_error(alignment.cost, expected[0]) > 1e-9
        next [example, result.fetch("band"), :distance] if relative_error(alignment.distance, expected[1]) > 1e-9
        next [example, result.fetch("band"), :path] unless Oracle.moves(alignment.path) == expected[2]
      end
    end
  end

  {"random.json" => "seeded random sequences", "ties.json" => "integer sequences full of ties"}.each do |file, label|
    describe label do
      let(:document) { Oracle.fixture("dtw_python/#{file}") }

      it "was generated with the symmetric1 step pattern" do
        expect(document.dig("generator", "step_pattern")).to(eq("symmetric1"))
      end

      %w[unconstrained sakoe_chiba slanted radius itakura].each do |kind|
        it "matches the cost, normalized distance and path under the #{kind} window" do
          expect(disagreements(document.fetch("cases"), kind)).to(eq([]))
        end
      end
    end
  end

  describe "coverage of the fixtures" do
    let(:random) { Oracle.fixture("dtw_python/random.json").fetch("cases") }
    let(:ties) { Oracle.fixture("dtw_python/ties.json").fetch("cases") }

    it "spans every metric" do
      expect(random.map { |example| example.fetch("metric") }.uniq).to(
        match_array(%w[euclidean manhattan chebyshev cosine])
      )
    end

    it "spans scalar and multivariate sequences" do
      dimensions = random.map { |example| Oracle.frames(example.fetch("a")).first.length }.uniq

      expect(dimensions).to(match_array([1, 2, 3, 4]))
    end

    it "spans single-frame and long sequences" do
      lengths = random.flat_map { |example| [example.fetch("a").length, example.fetch("b").length] }

      expect(lengths.minmax).to(eq([1, 40]))
    end

    it "contains windows that leave no admissible path" do
      outcomes = (random + ties).flat_map { |example|
        example.fetch("results").map { |result| result.fetch("cost").nil? }
      }

      expect(outcomes).to(include(true, false))
    end

    it "resolves hundreds of ties along the reference paths" do
      expect(ties.sum { |example| example.fetch("results").sum { |result| result.fetch("ties") } }).to(be > 400)
    end
  end
end
