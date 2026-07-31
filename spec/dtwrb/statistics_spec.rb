# frozen_string_literal: true

RSpec.describe DTW::Statistics do
  describe ".median" do
    it "returns the middle order statistic for an odd count" do
      expect(described_class.median([5.0, 1.0, 3.0])).to(eq(3.0))
    end

    it "averages the two central order statistics for an even count" do
      expect(described_class.median([1.0, 2.0, 3.0, 4.0])).to(eq(2.5))
    end

    it "does not depend on input order" do
      expect(described_class.median([9.0, 2.0, 7.0, 4.0])).to(eq(described_class.median([2.0, 4.0, 7.0, 9.0])))
    end

    it "returns a Float for integer input" do
      expect(described_class.median([1, 2, 3])).to(eql(2.0))
    end

    it "returns nil for an empty sample" do
      expect(described_class.median([])).to(be_nil)
    end

    it "resists extreme values" do
      expect(described_class.median([1.0, 2.0, 3.0, 4.0, 1.0e9])).to(eq(3.0))
    end
  end

  describe ".mean" do
    it "returns the arithmetic mean" do
      expect(described_class.mean([2.0, 4.0, 9.0])).to(eq(5.0))
    end

    it "returns nil for an empty sample" do
      expect(described_class.mean([])).to(be_nil)
    end

    it "is pulled by extreme values" do
      expect(described_class.mean([0.0, 0.0, 0.0, 100.0])).to(eq(25.0))
    end
  end

  describe ".median_absolute_deviation" do
    it "scales the median deviation for consistency with the normal distribution" do
      expect(described_class.median_absolute_deviation([1.0, 2.0, 3.0, 4.0, 100.0]))
        .to(be_within(1e-12).of(described_class::NORMAL_CONSISTENCY_SCALE))
    end

    it "vanishes for a constant sample" do
      expect(described_class.median_absolute_deviation([7.0, 7.0, 7.0, 7.0])).to(eq(0.0))
    end

    it "returns zero for a sample of one" do
      expect(described_class.median_absolute_deviation([3.0])).to(eq(0.0))
    end

    it "returns zero for an empty sample" do
      expect(described_class.median_absolute_deviation([])).to(eq(0.0))
    end

    it "is invariant under translation" do
      sample = [1.0, 4.0, 6.0, 9.0]
      shifted = sample.map { |value| value + 1000.0 }
      expect(described_class.median_absolute_deviation(shifted))
        .to(be_within(1e-9).of(described_class.median_absolute_deviation(sample)))
    end

    it "scales linearly with the sample" do
      sample = [1.0, 4.0, 6.0, 9.0]
      scaled = sample.map { |value| value * 3.0 }
      expect(described_class.median_absolute_deviation(scaled))
        .to(be_within(1e-9).of(3.0 * described_class.median_absolute_deviation(sample)))
    end

    it "ignores a minority of gross outliers" do
      clean = [10.0, 11.0, 12.0, 13.0, 14.0]
      contaminated = clean + [1.0e6]
      expect(described_class.median_absolute_deviation(contaminated))
        .to(be_within(1.0).of(described_class.median_absolute_deviation(clean)))
    end
  end

  describe ".standard_deviation" do
    it "applies Bessel's correction" do
      expect(described_class.standard_deviation([2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0]))
        .to(be_within(1e-9).of(Math.sqrt(32.0 / 7.0)))
    end

    it "vanishes for a constant sample" do
      expect(described_class.standard_deviation([3.0, 3.0, 3.0])).to(eq(0.0))
    end

    it "returns zero for a sample of one" do
      expect(described_class.standard_deviation([42.0])).to(eq(0.0))
    end
  end

  describe ".resolve" do
    it "maps a symbol to the registered estimator" do
      expect(described_class.resolve(:mean).call([1.0, 3.0])).to(eq(2.0))
    end

    it "accepts mad as an alias of the median absolute deviation" do
      expect(described_class.resolve(:mad)).to(eq(described_class.resolve(:median_absolute_deviation)))
    end

    it "returns any object that responds to call" do
      estimator = -> (values) { values.max }
      expect(described_class.resolve(estimator)).to(be(estimator))
    end

    it "raises for an unregistered name" do
      expect { described_class.resolve(:trimmed_mean) }
        .to(raise_error(DTW::UnknownStrategyError, /unknown estimator/))
    end
  end
end
