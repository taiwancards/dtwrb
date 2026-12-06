# frozen_string_literal: true

RSpec.describe DTW::Sequence do
  describe ".usable?" do
    it "accepts a populated array" do
      expect(described_class.usable?([[1.0]])).to(be(true))
    end

    it "rejects an empty array" do
      expect(described_class.usable?([])).to(be(false))
    end

    it "rejects nil" do
      expect(described_class.usable?(nil)).to(be(false))
    end
  end

  describe ".scalar?" do
    it "recognizes a sequence of numbers" do
      expect(described_class.scalar?([1.0, 2.0])).to(be(true))
    end

    it "recognizes a sequence of vectors" do
      expect(described_class.scalar?([[1.0], [2.0]])).to(be(false))
    end

    it "rejects an empty sequence" do
      expect(described_class.scalar?([])).to(be(false))
    end
  end

  describe ".vectorize" do
    it "wraps scalars into one-dimensional frames" do
      expect(described_class.vectorize([1.0, 2.0])).to(eq([[1.0], [2.0]]))
    end

    it "returns vector sequences untouched" do
      frames = [[1.0, 2.0], [3.0, 4.0]]

      expect(described_class.vectorize(frames)).to(be(frames))
    end

    it "rejects NaN in a scalar sequence" do
      expect { described_class.vectorize([1.0, Float::NAN]) }
        .to(raise_error(DTW::InvalidSequenceError, /finite number, got NaN/))
    end

    it "rejects an infinity in a scalar sequence" do
      expect { described_class.vectorize([1, Float::INFINITY]) }
        .to(raise_error(DTW::InvalidSequenceError, /got Infinity/))
    end

    it "rejects NaN in a vector frame" do
      expect { described_class.vectorize([[1.0, 2.0], [Float::NAN, 4.0]]) }
        .to(raise_error(DTW::InvalidSequenceError, /got NaN/))
    end

    it "rejects opposite infinities in one vector frame" do
      expect { described_class.vectorize([[Float::INFINITY, -Float::INFINITY]]) }
        .to(raise_error(DTW::InvalidSequenceError, /got Infinity/))
    end

    it "rejects a non-numeric value in a vector frame" do
      expect { described_class.vectorize([[1.0, "2.0"]]) }
        .to(raise_error(DTW::InvalidSequenceError, /got "2.0"/))
    end

    it "rejects a complex number" do
      expect { described_class.vectorize([Complex(3, 4)]) }
        .to(raise_error(DTW::InvalidSequenceError, /finite number, got \(3\+4i\)/))
    end

    it "rejects nil in a scalar sequence" do
      expect { described_class.vectorize([1.0, nil]) }.to(raise_error(DTW::InvalidSequenceError, /got nil/))
    end

    it "rejects a vector frame inside a scalar sequence" do
      expect { described_class.vectorize([1.0, [2.0]]) }.to(raise_error(DTW::InvalidSequenceError, /cannot mix/))
    end

    it "rejects a scalar inside a vector sequence" do
      expect { described_class.vectorize([[1.0], 2.0]) }.to(raise_error(DTW::InvalidSequenceError, /cannot mix/))
    end

    it "accepts finite frames whose sum overflows" do
      frames = [[Float::MAX, Float::MAX]]

      expect(described_class.vectorize(frames)).to(be(frames))
    end

    it "accepts integer frames" do
      frames = [[1, 2], [3, 4]]

      expect(described_class.vectorize(frames)).to(be(frames))
    end

    it "raises for a non-array argument" do
      expect { described_class.vectorize("sequence") }
        .to(raise_error(DTW::InvalidSequenceError, /got String/))
    end
  end

  describe ".scalarize" do
    it "unwraps one-dimensional frames into scalars" do
      expect(described_class.scalarize([[1.0], [2.0]])).to(eq([1.0, 2.0]))
    end

    it "inverts vectorize" do
      scalars = [3.0, 1.0, 4.0]

      expect(described_class.scalarize(described_class.vectorize(scalars))).to(eq(scalars))
    end
  end

  describe ".compact" do
    it "keeps only usable sequences" do
      expect(described_class.compact([nil, [], [1.0], [2.0]])).to(eq([[1.0], [2.0]]))
    end

    it "preserves the identity of the kept sequences" do
      sequence = [1.0, 2.0]

      expect(described_class.compact([nil, sequence]).first).to(be(sequence))
    end

    it "raises when nothing is usable" do
      expect { described_class.compact([nil, []]) }
        .to(raise_error(DTW::EmptyInputError, /at least one non-empty sequence/))
    end

    it "raises for a nil argument" do
      expect { described_class.compact(nil) }.to(raise_error(DTW::EmptyInputError))
    end
  end

  describe ".dimension_of" do
    it "reads the dimension from the first frame" do
      expect(described_class.dimension_of([[1.0, 2.0, 3.0]])).to(eq(3))
    end

    it "raises when frames are not vectors" do
      expect { described_class.dimension_of([1.0]) }
        .to(raise_error(DTW::InvalidSequenceError, /got Float/))
    end
  end

  describe ".assert_uniform_dimension!" do
    it "returns the shared dimension" do
      expect(described_class.assert_uniform_dimension!([[[1.0, 2.0]], [[3.0, 4.0]]])).to(eq(2))
    end

    it "raises when a frame is ragged inside one sequence" do
      expect { described_class.assert_uniform_dimension!([[[1.0, 2.0], [3.0]]]) }
        .to(raise_error(DTW::DimensionMismatchError, /dimension 2/))
    end

    it "raises when two sequences disagree" do
      expect { described_class.assert_uniform_dimension!([[[1.0, 2.0]], [[3.0, 4.0, 5.0]]]) }
        .to(raise_error(DTW::DimensionMismatchError))
    end
  end
end
