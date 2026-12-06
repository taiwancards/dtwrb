# frozen_string_literal: true

RSpec.describe DTW::Resampler do
  describe ".call" do
    it "returns the requested number of frames" do
      expect(described_class.call([[0.0], [1.0], [2.0]], 7).length).to(eq(7))
    end

    it "preserves the frame dimension" do
      expect(described_class.call([[0.0, 1.0], [2.0, 3.0]], 5).map(&:length).uniq).to(eq([2]))
    end

    it "preserves both endpoints" do
      resampled = described_class.call([[0.0], [5.0], [9.0]], 11)

      expect(resampled.first).to(eq([0.0]))
      expect(resampled.last).to(eq([9.0]))
    end

    it "interpolates linearly when upsampling" do
      expect(described_class.call([[0.0], [10.0]], 3)).to(eq([[0.0], [5.0], [10.0]]))
    end

    it "selects evenly spaced frames when downsampling" do
      expect(described_class.call([[0.0], [1.0], [2.0], [3.0], [4.0]], 3)).to(eq([[0.0], [2.0], [4.0]]))
    end

    it "reproduces a linear ramp at its original resolution" do
      ramp = Array.new(6) { |index| [index.to_f] }

      expect(described_class.call(ramp, 6)).to(eq(ramp))
    end

    it "interpolates every axis independently" do
      expect(described_class.call([[0.0, 10.0], [10.0, 0.0]], 3)).to(eq([[0.0, 10.0], [5.0, 5.0], [10.0, 0.0]]))
    end

    it "replicates a single frame" do
      expect(described_class.call([[2.0, 3.0]], 4)).to(eq([[2.0, 3.0]] * 4))
    end

    it "keeps the first frame when reduced to a single frame" do
      expect(described_class.call([[1.0], [2.0], [3.0]], 1)).to(eq([[1.0]]))
    end

    it "returns an empty result for empty input" do
      expect(described_class.call([], 5)).to(eq([]))
    end

    it "coerces integer frames to Float" do
      expect(described_class.call([[1], [3]], 2)).to(eq([[1.0], [3.0]]))
    end

    it "resamples a scalar sequence into a scalar sequence" do
      expect(described_class.call([0.0, 10.0, 20.0, 40.0], 7)).to(eq([0.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0]))
    end

    it "replicates a single scalar as Float" do
      expect(described_class.call([2], 3)).to(eq([2.0, 2.0, 2.0]))
    end

    it "rejects a non-finite scalar" do
      expect { described_class.call([0.0, Float::NAN], 3) }.to(raise_error(DTW::InvalidSequenceError))
    end

    it "rejects a non-positive length" do
      expect { described_class.call([[1.0]], 0) }.to(raise_error(ArgumentError, /positive/))
    end

    it "does not alias the input frames" do
      frames = [[1.0, 2.0]]
      described_class.call(frames, 3).first[0] = 99.0

      expect(frames.first).to(eq([1.0, 2.0]))
    end
  end
end
