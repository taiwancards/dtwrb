# frozen_string_literal: true

RSpec.describe DTW::Metrics do
  describe DTW::Metrics::Euclidean do
    it "computes the L2 norm of the difference" do
      expect(described_class.call([0.0, 0.0], [3.0, 4.0])).to(eq(5.0))
    end

    it "returns zero for coincident points" do
      expect(described_class.call([1.5, -2.0, 7.0], [1.5, -2.0, 7.0])).to(eq(0.0))
    end

    it "is symmetric" do
      expect(described_class.call([1.0, 2.0], [4.0, 6.0])).to(eq(described_class.call([4.0, 6.0], [1.0, 2.0])))
    end

    it "returns a Float for integer input" do
      expect(described_class.call([0, 0], [3, 4])).to(be_a(Float))
    end
  end

  describe DTW::Metrics::Manhattan do
    it "computes the L1 norm of the difference" do
      expect(described_class.call([0.0, 0.0], [3.0, 4.0])).to(eq(7.0))
    end

    it "accumulates absolute deviations across all axes" do
      expect(described_class.call([1.0, -1.0, 2.0], [-1.0, 1.0, 2.0])).to(eq(4.0))
    end
  end

  describe DTW::Metrics::Chebyshev do
    it "computes the L-infinity norm of the difference" do
      expect(described_class.call([0.0, 0.0], [3.0, 4.0])).to(eq(4.0))
    end

    it "ignores axes below the maximum deviation" do
      expect(described_class.call([0.0, 0.0, 0.0], [1.0, 9.0, 2.0])).to(eq(9.0))
    end
  end

  describe DTW::Metrics::Cosine do
    it "returns zero for parallel vectors" do
      expect(described_class.call([1.0, 2.0], [2.0, 4.0])).to(be_within(1e-12).of(0.0))
    end

    it "returns one for orthogonal vectors" do
      expect(described_class.call([1.0, 0.0], [0.0, 1.0])).to(be_within(1e-12).of(1.0))
    end

    it "returns two for antiparallel vectors" do
      expect(described_class.call([1.0, 0.0], [-1.0, 0.0])).to(be_within(1e-12).of(2.0))
    end

    it "returns zero when both vectors vanish" do
      expect(described_class.call([0.0, 0.0], [0.0, 0.0])).to(eq(0.0))
    end

    it "returns one when exactly one vector vanishes" do
      expect(described_class.call([0.0, 0.0], [1.0, 1.0])).to(eq(1.0))
    end

    it "is invariant to positive scaling" do
      unscaled = described_class.call([1.0, 2.0], [3.0, 1.0])
      scaled = described_class.call([10.0, 20.0], [3.0, 1.0])
      expect(scaled).to(be_within(1e-12).of(unscaled))
    end
  end

  describe ".assert_conformable!" do
    it "raises when dimensions differ" do
      expect { DTW::Metrics::Euclidean.call([1.0, 2.0], [1.0]) }
        .to(raise_error(DTW::DimensionMismatchError, /equal dimensions/))
    end
  end

  describe ".resolve" do
    it "maps a symbol to the registered metric" do
      expect(described_class.resolve(:manhattan)).to(be(DTW::Metrics::Manhattan))
    end

    it "returns any object that responds to call" do
      metric = -> (left, right) { (left.first - right.first).abs }
      expect(described_class.resolve(metric)).to(be(metric))
    end

    it "raises for an unregistered name" do
      expect { described_class.resolve(:mahalanobis) }
        .to(raise_error(DTW::UnknownStrategyError, /unknown metric/))
    end

    it "defaults to the Euclidean distance" do
      expect(described_class::DEFAULT).to(be(DTW::Metrics::Euclidean))
    end
  end
end
