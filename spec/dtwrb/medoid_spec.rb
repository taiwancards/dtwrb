# frozen_string_literal: true

RSpec.describe DTW::Medoid do
  subject(:medoid) { described_class.new }

  def constant_sequence(value, length = 4) = Array.new(length) { [value.to_f] }

  describe "#call" do
    it "returns the sequence minimizing the total distance to the others" do
      sequences = [0.0, 5.0, 6.0, 7.0, 20.0].map { |value| constant_sequence(value) }

      expect(medoid.call(sequences)).to(eq(constant_sequence(6.0)))
    end

    it "returns an object taken from the input" do
      sequences = [0.0, 5.0, 6.0].map { |value| constant_sequence(value) }

      expect(sequences).to(include(be_equal(medoid.call(sequences))))
    end

    it "returns the only sequence of a singleton set" do
      sequence = constant_sequence(3.0)

      expect(medoid.call([sequence])).to(be(sequence))
    end

    it "returns the first sequence when two are equidistant" do
      first = constant_sequence(1.0)
      second = constant_sequence(9.0)

      expect(medoid.call([first, second])).to(be(first))
    end

    it "ignores empty and nil entries" do
      sequences = [nil, [], constant_sequence(4.0)]

      expect(medoid.call(sequences)).to(eq(constant_sequence(4.0)))
    end

    it "accepts scalar sequences" do
      expect(medoid.call([[0.0, 0.0], [5.0, 5.0], [6.0, 6.0]])).to(eq([5.0, 5.0]))
    end

    it "is deterministic" do
      sequences = Array.new(30) { |index| constant_sequence(index) }

      expect(medoid.call(sequences)).to(eq(medoid.call(sequences)))
    end

    it "raises when no sequence is usable" do
      expect { medoid.call([nil, []]) }.to(raise_error(DTW::EmptyInputError, /at least one/))
    end
  end

  describe "subsampling" do
    it "evaluates at most the configured number of candidates" do
      aligner = instance_double(DTW::Aligner, distance: 1.0)
      sequences = Array.new(50) { |index| constant_sequence(index) }

      described_class.new(aligner: aligner, sample_size: 4).call(sequences)

      expect(aligner).to(have_received(:distance).exactly(6).times)
    end

    it "draws candidates uniformly across the input" do
      sequences = Array.new(24) { |index| constant_sequence(index) }

      expect(described_class.new(sample_size: 4).call(sequences)).to(eq(constant_sequence(6)))
    end

    it "evaluates every sequence when the set is small" do
      aligner = instance_double(DTW::Aligner, distance: 1.0)
      sequences = Array.new(4) { |index| constant_sequence(index) }

      described_class.new(aligner: aligner).call(sequences)

      expect(aligner).to(have_received(:distance).exactly(6).times)
    end

    it "rejects a non-positive sample size" do
      expect { described_class.new(sample_size: 0) }.to(raise_error(ArgumentError, /positive/))
    end
  end

  describe "dependency injection" do
    it "delegates distance computation to the injected aligner" do
      aligner = instance_double(DTW::Aligner, distance: 1.0)

      described_class.new(aligner: aligner).call([constant_sequence(1), constant_sequence(2)])

      expect(aligner).to(have_received(:distance).once)
    end

    it "honors the metric of the injected aligner" do
      aligner = DTW::Aligner.new(metric: :manhattan)

      expect(described_class.new(aligner: aligner).aligner).to(be(aligner))
    end

    it "is immutable once constructed" do
      expect(medoid).to(be_frozen)
    end
  end
end
