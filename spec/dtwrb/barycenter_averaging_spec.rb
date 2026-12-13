# frozen_string_literal: true

RSpec.describe DTW::BarycenterAveraging do
  subject(:averaging) { described_class.new }

  let(:prototype) { [0.0, 1.0, 2.0, 3.0, 4.0] }
  let(:warped_copies) do
    [
      [0.0, 1.0, 2.0, 3.0, 4.0],
      [0.0, 0.0, 1.0, 2.0, 3.0, 4.0],
      [0.0, 1.0, 2.0, 2.0, 3.0, 4.0],
      [0.0, 1.0, 2.0, 3.0, 4.0, 4.0]
    ]
  end

  def constant_sequences(values, length = 4)
    values.map { |value| Array.new(length) { value.to_f } }
  end

  describe "#call" do
    it "returns a prototype of the requested length" do
      expect(averaging.call(warped_copies, length: 7).length).to(eq(7))
    end

    it "preserves the frame dimension" do
      sequences = [[[0.0, 1.0], [2.0, 3.0]], [[0.0, 1.0], [2.0, 3.0], [4.0, 5.0]]]

      expect(averaging.call(sequences, length: 4).dimension).to(eq(2))
    end

    it "counts the sequences that contributed" do
      expect(averaging.call(warped_copies, length: 5).count).to(eq(4))
    end

    it "reproduces the common sequence when all inputs coincide" do
      sequences = Array.new(3) { prototype.dup }

      expect(averaging.call(sequences, length: 5).center).to(eq(prototype))
    end

    it "reports zero dispersion when all inputs coincide" do
      sequences = Array.new(3) { prototype.dup }

      expect(averaging.call(sequences, length: 5).dispersion).to(all(eq(0.0)))
    end

    it "recovers a prototype from copies warped in time" do
      expect(averaging.call(warped_copies, length: 5).center).to(eq(prototype))
    end

    it "reports the dispersion of the values associated with each frame" do
      tight = averaging.call(constant_sequences([9.0, 10.0, 11.0]), length: 4)
      scattered = averaging.call(constant_sequences([0.0, 10.0, 20.0]), length: 4)

      expect(tight.dispersion).to(all(be_within(1e-12).of(1.4826)))
      expect(scattered.dispersion).to(all(be_within(1e-12).of(14.826)))
    end
  end

  describe "one refinement pass" do
    let(:pair) { [[0.0, 1.0, 3.0], [0.0, 2.0, 2.0, 4.0]] }

    def one_pass(aggregator) = described_class.new(aggregator: aggregator, iterations: 1, tolerance: 0.0)

    it "reproduces a hand-computed mean barycenter" do
      result = one_pass(:mean).call(pair, length: 3)

      expect(result.center).to(eq([0.0, 5.0 / 3, 3.5]))
      expect(result.dispersion).to(eq([0.0, 0.0, 0.5 * 1.4826]))
    end

    it "reproduces a hand-computed median barycenter" do
      expect(one_pass(:median).call(pair, length: 3).center).to(eq([0.0, 2.0, 3.5]))
    end

    it "agrees with an independent pass built on exhaustive alignment" do
      random = Random.new(20261213)
      admissible = Oracle.admissible({"kind" => "sakoe_chiba", "ratio" => DTW::Bands::DEFAULT_RATIO})

      12.times do |index|
        dimension = random.rand(1..3)
        sequences = Array.new(random.rand(2..4)) do
          Array.new(random.rand(2..6)) { Array.new(dimension) { random.rand(-2.0..2.0) } }
        end

        length = random.rand(2..5)
        aggregator, aggregate = index.even? ? [:mean, Oracle.method(:mean)] : [:median, Oracle.method(:median)]
        expected = Oracle.barycenter_step(sequences, length: length, aggregate: aggregate, admissible: admissible)
        actual = one_pass(aggregator).call(sequences, length: length).center

        expect(actual.map(&:length)).to(eq(expected.map(&:length)))
        expect(actual.flatten.zip(expected.flatten).map { |left, right| (left - right).abs }.max).to(be <= 1e-12)
      end
    end
  end

  describe "prototype length" do
    it "defaults to the rounded mean length of the sample" do
      sequences = [[1.0] * 4, [1.0] * 6, [1.0] * 8]

      expect(averaging.call(sequences).length).to(eq(6))
    end

    it "honors an explicit length" do
      expect(averaging.call(warped_copies, length: 3).length).to(eq(3))
    end

    it "rejects a non-positive length" do
      expect { averaging.call(warped_copies, length: 0) }.to(raise_error(ArgumentError, /positive/))
    end
  end

  describe "sequence representation" do
    it "returns a scalar prototype for scalar input" do
      expect(averaging.call(warped_copies, length: 5).center).to(all(be_a(Float)))
    end

    it "returns vector frames for vector input" do
      sequences = warped_copies.map { |sequence| sequence.map { |value| [value] } }

      expect(averaging.call(sequences, length: 5).center).to(all(be_a(Array)))
    end

    it "agrees between scalar and wrapped representations" do
      wrapped = warped_copies.map { |sequence| sequence.map { |value| [value] } }

      expect(averaging.call(warped_copies, length: 5).center)
        .to(eq(averaging.call(wrapped, length: 5).center.map(&:first)))
    end
  end

  describe "robustness of the aggregator" do
    let(:contaminated) { constant_sequences([0.0, 0.0, 0.0, 0.0, 0.0, 100.0]) }

    it "ignores a minority outlier under median aggregation" do
      center = described_class.new(aggregator: :median).call(contaminated, length: 4).center

      expect(center.flatten.max).to(be_within(1e-9).of(0.0))
    end

    it "is pulled towards a minority outlier under mean aggregation" do
      center = described_class.new(aggregator: :mean).call(contaminated, length: 4).center

      expect(center.flatten).to(all(be_within(1e-12).of(100.0 / 6)))
    end

    it "reports the robust sigma as the default dispersion" do
      result = averaging.call(constant_sequences([0.0, 1.0, 10.0]), length: 4)

      expect(result.dispersion).to(all(be_within(1e-12).of(1.4826)))
    end

    it "reports the same dispersion under the deprecated :mad key" do
      sequences = warped_copies + [[0.5, 1.5, 2.5, 3.5]]

      expect(described_class.new(dispersion: :mad).call(sequences, length: 5).dispersion)
        .to(eq(averaging.call(sequences, length: 5).dispersion))
    end

    it "rejects a non-finite observation" do
      expect { averaging.call([[1.0, Float::NAN, 3.0], [1.0, 2.0, 3.0]], length: 3) }
        .to(raise_error(DTW::InvalidSequenceError, /finite/))
    end

    it "accepts the standard deviation as a dispersion estimator" do
      result = described_class.new(dispersion: :standard_deviation).call(constant_sequences([0.0, 10.0]), length: 4)

      expect(result.dispersion.flatten.max).to(be_within(1e-9).of(Math.sqrt(50.0)))
    end

    it "rejects an unregistered aggregator" do
      expect { described_class.new(aggregator: :mode) }.to(raise_error(DTW::UnknownStrategyError))
    end
  end

  describe "refinement" do
    it "returns the resampled medoid when no iteration is requested" do
      sequences = warped_copies.map { |sequence| sequence.map { |value| [value] } }
      expected = DTW::Resampler.call(DTW.medoid(sequences), 5)

      expect(described_class.new(iterations: 0).call(sequences, length: 5).center).to(eq(expected))
    end

    it "stops changing the prototype once converged" do
      four = described_class.new(iterations: 4).call(warped_copies, length: 5).center
      twenty = described_class.new(iterations: 20).call(warped_copies, length: 5).center

      expect(twenty).to(eq(four))
    end

    it "stops after the first pass whose mean update is below the tolerance" do
      observations = [
        [0.0, 1.0, 2.1, 3.0, 4.0],
        [0.0, 0.0, 1.2, 2.0, 3.1, 4.0],
        [0.0, 0.9, 2.0, 2.0, 2.9, 4.2],
        [0.1, 1.1, 2.0, 3.2, 4.0]
      ]
      lenient = described_class.new(tolerance: Float::INFINITY).call(observations, length: 5)

      expect(lenient).to(eq(described_class.new(iterations: 1).call(observations, length: 5)))
      expect(lenient).not_to(eq(averaging.call(observations, length: 5)))
    end

    it "rejects a negative iteration count" do
      expect { described_class.new(iterations: -1) }.to(raise_error(ArgumentError, /non-negative/))
    end

    it "rejects a negative tolerance" do
      expect { described_class.new(tolerance: -1.0) }.to(raise_error(ArgumentError, /non-negative/))
    end
  end

  describe "degenerate input" do
    it "ignores nil and empty sequences" do
      expect(averaging.call([nil, [], *warped_copies], length: 5).count).to(eq(4))
    end

    it "raises when no sequence is usable" do
      expect { averaging.call([nil, []]) }.to(raise_error(DTW::EmptyInputError, /at least one/))
    end

    it "raises when frame dimensions disagree between sequences" do
      expect { averaging.call([[[1.0, 2.0]], [[1.0, 2.0, 3.0]]]) }
        .to(raise_error(DTW::DimensionMismatchError))
    end

    it "averages a single sequence into its own resampling" do
      expect(averaging.call([prototype], length: 5).center).to(eq(prototype))
    end
  end

  describe "multivariate input" do
    let(:sequences) do
      [
        [[0.0, 5.0], [2.0, 5.0], [4.0, 5.0]],
        [[0.0, 5.0], [3.0, 5.0], [4.0, 5.0]],
        [[0.0, 5.0], [1.0, 5.0], [4.0, 5.0]]
      ]
    end

    it "averages every coordinate independently" do
      expect(averaging.call(sequences, length: 3).center).to(eq([[0.0, 5.0], [2.0, 5.0], [4.0, 5.0]]))
    end

    it "reports dispersion only for the coordinate that varies" do
      dispersion = averaging.call(sequences, length: 3).dispersion

      expect(dispersion.map(&:last)).to(all(eq(0.0)))
      expect(dispersion[1].first).to(be > 0.0)
    end

    it "aligns copies warped in time regardless of dimension" do
      stretched = sequences.map { |frames| [frames.first, *frames] }

      expect(averaging.call(stretched, length: 3).center).to(eq([[0.0, 5.0], [2.0, 5.0], [4.0, 5.0]]))
    end
  end

  describe "input safety" do
    it "does not mutate the given sequences" do
      sequences = Marshal.load(Marshal.dump(warped_copies))
      snapshot = Marshal.load(Marshal.dump(sequences))

      averaging.call(sequences, length: 5)

      expect(sequences).to(eq(snapshot))
    end

    it "does not share frames with the returned prototype" do
      sequences = [[[1.0, 2.0], [3.0, 4.0]]]
      center = averaging.call(sequences, length: 2).center
      center.first[0] = 99.0

      expect(sequences.first.first).to(eq([1.0, 2.0]))
    end
  end

  describe "dependency injection" do
    it "aligns through the injected aligner" do
      calls = 0
      metric = lambda do |left, right|
        calls += 1
        DTW::Metrics::Euclidean.call(left, right)
      end

      counting = DTW::Aligner.new(metric: metric)

      described_class.new(aligner: counting).call(warped_copies, length: 5)

      expect(calls).to(be > 0)
    end

    it "is immutable once constructed" do
      expect(averaging).to(be_frozen)
    end
  end
end
