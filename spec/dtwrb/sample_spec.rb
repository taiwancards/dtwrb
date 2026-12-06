# frozen_string_literal: true

RSpec.describe DTW::Sample do
  describe ".of" do
    it "vectorizes scalar sequences" do
      expect(described_class.of([[1.0, 2.0], [3.0, 4.0]]).sequences).to(eq([[[1.0], [2.0]], [[3.0], [4.0]]]))
    end

    it "marks a scalar sample as scalar" do
      expect(described_class.of([[1.0, 2.0]])).to(be_scalar)
    end

    it "marks a vector sample as non-scalar" do
      expect(described_class.of([[[1.0, 2.0]]])).not_to(be_scalar)
    end

    it "reads the shared frame dimension" do
      expect(described_class.of([[[1.0, 2.0, 3.0]], [[4.0, 5.0, 6.0]]]).dimension).to(eq(3))
    end

    it "reports dimension one for scalar sequences" do
      expect(described_class.of([[1.0, 2.0]]).dimension).to(eq(1))
    end

    it "drops nil and empty sequences" do
      expect(described_class.of([nil, [], [1.0], [2.0]]).count).to(eq(2))
    end

    it "treats a mixture of scalar and vector sequences as non-scalar" do
      expect(described_class.of([[1.0], [[2.0]]])).not_to(be_scalar)
    end

    it "rejects a non-finite value in any sequence" do
      expect { described_class.of([[1.0, 2.0], [3.0, Float::INFINITY]]) }
        .to(raise_error(DTW::InvalidSequenceError, /got Infinity/))
    end

    it "rejects a sequence that mixes scalars and vectors" do
      expect { described_class.of([[[1.0], 2.0]]) }.to(raise_error(DTW::InvalidSequenceError, /cannot mix/))
    end

    it "raises when nothing is usable" do
      expect { described_class.of([nil, []]) }.to(raise_error(DTW::EmptyInputError))
    end

    it "raises when frame dimensions disagree" do
      expect { described_class.of([[[1.0, 2.0]], [[3.0]]]) }.to(raise_error(DTW::DimensionMismatchError))
    end
  end

  describe "#mean_length" do
    it "rounds the arithmetic mean of the sequence lengths" do
      expect(described_class.of([[1.0] * 4, [1.0] * 6, [1.0] * 8]).mean_length).to(eq(6))
    end

    it "rounds half upwards" do
      expect(described_class.of([[1.0] * 4, [1.0] * 5]).mean_length).to(eq(5))
    end

    it "never falls below one" do
      expect(described_class.of([[1.0]]).mean_length).to(eq(1))
    end
  end
end
