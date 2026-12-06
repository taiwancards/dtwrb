# frozen_string_literal: true

RSpec.describe DTW::Aligner do
  subject(:aligner) { described_class.new }

  let(:unconstrained) { described_class.new(band: :unconstrained) }
  let(:random) { Random.new(20260731) }

  def random_sequence(length, dimension = 3)
    Array.new(length) { Array.new(dimension) { random.rand(-5.0..5.0) } }
  end

  def counting_metric(counter)
    lambda do |frame_a, frame_b|
      counter[:calls] += 1
      DTW::Metrics::Euclidean.call(frame_a, frame_b)
    end
  end

  describe "#align" do
    it "reproduces a hand-computed cost matrix" do
      alignment = aligner.align([0.0, 1.0, 2.0], [0.0, 2.0])

      expect(alignment.cost).to(eq(1.0))
      expect(alignment.path).to(eq([[0, 0], [1, 0], [2, 1]]))
      expect(alignment.distance).to(be_within(1e-12).of(1.0 / 3))
    end

    it "vanishes for identical sequences" do
      sequence = random_sequence(15)

      expect(aligner.align(sequence, sequence).distance).to(eq(0.0))
    end

    it "walks the diagonal for identical sequences of equal length" do
      sequence = random_sequence(6)

      expect(aligner.align(sequence, sequence).path).to(eq((0...6).map { |index| [index, index] }))
    end

    it "vanishes for a copy stretched in time" do
      expect(aligner.align([1.0, 2.0, 3.0], [1.0, 1.0, 2.0, 3.0, 3.0]).distance).to(eq(0.0))
    end

    it "vanishes for a copy compressed in time" do
      expect(aligner.align([4.0, 4.0, 4.0, 9.0, 9.0], [4.0, 9.0]).distance).to(eq(0.0))
    end

    it "is symmetric in its arguments" do
      left = random_sequence(12)
      right = random_sequence(19)

      expect(unconstrained.align(left, right).cost).to(be_within(1e-12).of(unconstrained.align(right, left).cost))
    end

    it "grows with the separation between sequences" do
      near = aligner.distance([0.0, 0.0, 0.0], [1.0, 1.0, 1.0])
      far = aligner.distance([0.0, 0.0, 0.0], [9.0, 9.0, 9.0])

      expect(far).to(be > near)
    end
  end

  describe "warping path" do
    let(:alignment) { unconstrained.align(random_sequence(13), random_sequence(21)) }

    it "starts at the first frame of both sequences" do
      expect(alignment.path.first).to(eq([0, 0]))
    end

    it "ends at the last frame of both sequences" do
      expect(alignment.path.last).to(eq([12, 20]))
    end

    it "never moves backwards" do
      alignment.path.each_cons(2) do |(row, column), (next_row, next_column)|
        expect(next_row).to(be >= row)
        expect(next_column).to(be >= column)
      end
    end

    it "advances each index by at most one frame per step" do
      alignment.path.each_cons(2) do |(row, column), (next_row, next_column)|
        expect(next_row - row).to(be <= 1)
        expect(next_column - column).to(be <= 1)
      end
    end

    it "advances at least one index per step" do
      alignment.path.each_cons(2) do |(row, column), (next_row, next_column)|
        expect((next_row - row) + (next_column - column)).to(be >= 1)
      end
    end

    it "covers every frame of both sequences" do
      expect(alignment.path.map(&:first).uniq).to(eq((0...13).to_a))
      expect(alignment.path.map(&:last).uniq).to(eq((0...21).to_a))
    end
  end

  describe "band constraint" do
    it "never yields a lower accumulated cost than the unconstrained optimum" do
      10.times do
        left = random_sequence(random.rand(5..25))
        right = random_sequence(random.rand(5..25))

        expect(described_class.new(band: 0.0).align(left, right).cost)
          .to(be >= unconstrained.align(left, right).cost - 1e-12)
      end
    end

    it "forbids the shift required by an off-diagonal optimum" do
      left = [1.0, 2.0, 3.0, 0.0, 0.0, 0.0]
      right = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0]

      expect(described_class.new(band: 0.0).align(left, right).cost)
        .to(be > unconstrained.align(left, right).cost)
    end

    it "coincides with the unconstrained optimum once the band spans the grid" do
      left = random_sequence(14)
      right = random_sequence(11)

      expect(described_class.new(band: 1.0).align(left, right).cost)
        .to(be_within(1e-12).of(unconstrained.align(left, right).cost))
    end

    it "evaluates fewer cells than the full grid" do
      left = random_sequence(40)
      right = random_sequence(40)
      banded = {calls: 0}
      full = {calls: 0}

      described_class.new(metric: counting_metric(banded), band: 0.1).align(left, right)
      described_class.new(metric: counting_metric(full), band: :unconstrained).align(left, right)

      expect(banded[:calls]).to(be < full[:calls])
    end
  end

  describe "optimality" do
    def monotone_paths(rows, columns, row = 0, column = 0)
      return [[[row, column]]] if row == rows - 1 && column == columns - 1

      steps = []
      steps << [row + 1, column] if row + 1 < rows
      steps << [row, column + 1] if column + 1 < columns
      steps << [row + 1, column + 1] if row + 1 < rows && column + 1 < columns

      steps.flat_map do |next_row, next_column|
        monotone_paths(rows, columns, next_row, next_column).map { |tail| [[row, column]] + tail }
      end
    end

    def exhaustive_cost(left, right)
      monotone_paths(left.length, right.length)
        .map { |path| path.sum { |row, column| (left[row] - right[column]).abs } }
        .min
    end

    it "matches an exhaustive search over every monotone path" do
      8.times do
        left = Array.new(random.rand(2..5)) { random.rand(-3.0..3.0) }
        right = Array.new(random.rand(2..5)) { random.rand(-3.0..3.0) }

        expect(unconstrained.align(left, right).cost).to(be_within(1e-12).of(exhaustive_cost(left, right)))
      end
    end

    it "returns a path whose local distances sum to the accumulated cost" do
      left = random_sequence(9)
      right = random_sequence(14)
      alignment = unconstrained.align(left, right)
      total = alignment.path.sum { |row, column| DTW::Metrics::Euclidean.call(left[row], right[column]) }

      expect(total).to(be_within(1e-9).of(alignment.cost))
    end
  end

  describe "degenerate input" do
    it "returns the undefined alignment when the first sequence is empty" do
      expect(aligner.align([], [[1.0]])).to(be(DTW::Alignment::UNDEFINED))
    end

    it "returns the undefined alignment when the second sequence is empty" do
      expect(aligner.align([[1.0]], [])).to(be(DTW::Alignment::UNDEFINED))
    end

    it "reports an infinite distance for an empty sequence" do
      expect(aligner.distance([], [])).to(eq(Float::INFINITY))
    end

    it "aligns single-frame sequences" do
      expect(aligner.align([[3.0]], [[7.0]]).distance).to(eq(4.0))
    end
  end

  describe "unreachable end cell" do
    let(:diagonal_only) do
      Class
        .new do
          def radius(*) = 0

          def bounds(row, _rows, _columns) = [row, row]
        end
        .new
    end

    let(:radius_zero) { Class.new { def radius(*) = 0 }.new }

    it "returns the undefined alignment when custom bounds exclude the end cell" do
      alignment = described_class.new(band: diagonal_only).align([1.0, 2.0, 3.0], [1.0, 2.0, 3.0, 4.0, 5.0])

      expect(alignment).to(be(DTW::Alignment::UNDEFINED))
      expect(alignment.distance).to(eq(Float::INFINITY))
    end

    it "widens a radius-only band to the length difference" do
      alignment = described_class.new(band: radius_zero).align([1.0, 2.0, 3.0], [1.0, 2.0, 3.0, 4.0, 5.0])

      expect(alignment.cost).to(eq(3.0))
      expect(alignment.path).to(eq([[0, 0], [1, 1], [2, 2], [2, 3], [2, 4]]))
    end

    it "leaves a radius-only band unchanged where the end cell is reachable" do
      left = [0.0, 0.0, 5.0]
      right = [0.0, 5.0, 5.0]

      expect(described_class.new(band: radius_zero).align(left, right).cost).to(eq(5.0))
      expect(unconstrained.align(left, right).cost).to(eq(0.0))
    end

    it "returns the undefined alignment when the local distance is not finite" do
      infinite = described_class.new(metric: -> (_left, _right) { Float::INFINITY })

      expect(infinite.align([1.0, 2.0], [1.0, 2.0])).to(be(DTW::Alignment::UNDEFINED))
    end
  end

  describe "non-finite input" do
    it "rejects NaN" do
      expect { aligner.align([1.0, Float::NAN, 3.0], [1.0, 2.0, 3.0]) }
        .to(raise_error(DTW::InvalidSequenceError, /finite number, got NaN/))
    end

    it "rejects an infinity inside a vector frame" do
      expect { aligner.align([[1.0, 2.0]], [[1.0, -Float::INFINITY]]) }
        .to(raise_error(DTW::InvalidSequenceError, /got -Infinity/))
    end

    it "rejects a sequence that mixes scalars and vectors" do
      expect { aligner.distance([1.0, [2.0]], [1.0, 2.0]) }
        .to(raise_error(DTW::InvalidSequenceError, /cannot mix/))
    end
  end

  describe "sequence representation" do
    it "treats scalar sequences as one-dimensional frames" do
      expect(aligner.distance([1.0, 5.0, 2.0], [1.0, 4.0, 2.0]))
        .to(eq(aligner.distance([[1.0], [5.0], [2.0]], [[1.0], [4.0], [2.0]])))
    end

    it "raises when frame dimensions disagree" do
      expect { aligner.align([[1.0, 2.0]], [[1.0, 2.0, 3.0]]) }
        .to(raise_error(DTW::DimensionMismatchError))
    end
  end

  describe "dependency injection" do
    it "uses the configured local distance" do
      constant = described_class.new(metric: -> (_left, _right) { 1.0 })

      expect(constant.distance(random_sequence(7), random_sequence(9))).to(eq(1.0))
    end

    it "resolves a metric given by name" do
      expect(described_class.new(metric: :manhattan).metric).to(be(DTW::Metrics::Manhattan))
    end

    it "resolves a band given as a ratio" do
      expect(described_class.new(band: 0.4).band).to(eq(DTW::Bands::SakoeChiba.new(ratio: 0.4)))
    end

    it "is immutable once constructed" do
      expect(aligner).to(be_frozen)
    end
  end
end
