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

  describe ".robust_sigma" do
    it "returns 1.4826 times the median absolute deviation" do
      expect(described_class.robust_sigma([2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0])).to(be_within(1e-12).of(0.7413))
    end

    it "yields the raw median absolute deviation when divided by 1.4826" do
      expect(described_class.robust_sigma([1.0, 2.0, 3.0, 4.0, 100.0]) / 1.4826).to(be_within(1e-12).of(1.0))
    end

    it "returns zero for fewer than two values" do
      expect([described_class.robust_sigma([]), described_class.robust_sigma([3.0])]).to(eq([0.0, 0.0]))
    end

    it "vanishes for a constant sample" do
      expect(described_class.robust_sigma([7.0, 7.0, 7.0, 7.0])).to(eq(0.0))
    end

    it "is invariant under translation" do
      sample = [1.0, 4.0, 6.0, 9.0]
      shifted = sample.map { |value| value + 1000.0 }

      expect(described_class.robust_sigma(shifted)).to(be_within(1e-9).of(described_class.robust_sigma(sample)))
    end

    it "scales linearly with the sample" do
      sample = [1.0, 4.0, 6.0, 9.0]
      scaled = sample.map { |value| value * 3.0 }

      expect(described_class.robust_sigma(scaled)).to(be_within(1e-9).of(3.0 * described_class.robust_sigma(sample)))
    end

    it "ignores a minority of gross outliers" do
      clean = [10.0, 11.0, 12.0, 13.0, 14.0]

      expect(described_class.robust_sigma(clean + [1.0e6])).to(be_within(1.0).of(described_class.robust_sigma(clean)))
    end
  end

  describe ".median_absolute_deviation, deprecated" do
    around do |example|
      enabled = Warning[:deprecated]
      example.run
    ensure
      Warning[:deprecated] = enabled
    end

    it "returns exactly the value of robust_sigma" do
      Warning[:deprecated] = false
      random = Random.new(20261206)

      50.times do
        sample = Array.new(random.rand(0..20)) { random.rand(-50.0..50.0) }
        expect(described_class.median_absolute_deviation(sample)).to(eql(described_class.robust_sigma(sample)))
      end
    end

    it "warns when deprecation warnings are enabled" do
      Warning[:deprecated] = true

      expect { described_class.median_absolute_deviation([1.0, 2.0]) }
        .to(output(/median_absolute_deviation is deprecated.*robust_sigma \/ 1\.4826/).to_stderr)
    end

    it "stays silent when deprecation warnings are disabled" do
      Warning[:deprecated] = false

      expect { described_class.median_absolute_deviation([1.0, 2.0]) }.not_to(output.to_stderr)
    end

    it "warns about the :mad and :median_absolute_deviation keys" do
      Warning[:deprecated] = true

      expect { described_class.resolve(:mad) }.to(output(/:mad is deprecated, use :robust_sigma/).to_stderr)
      expect { described_class.resolve(:median_absolute_deviation) }.to(output(/use :robust_sigma/).to_stderr)
    end

    it "does not warn about :robust_sigma" do
      Warning[:deprecated] = true

      expect { described_class.resolve(:robust_sigma) }.not_to(output.to_stderr)
    end

    it "does not warn when the barycenter uses its default dispersion" do
      Warning[:deprecated] = true

      expect { DTW.barycenter([[1.0, 2.0, 3.0], [1.0, 2.5, 3.0]], length: 3) }.not_to(output.to_stderr)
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

    it "maps :robust_sigma to the scaled median absolute deviation" do
      expect(described_class.resolve(:robust_sigma).call([1.0, 2.0, 3.0, 4.0, 100.0])).to(be_within(1e-12).of(1.4826))
    end

    it "keeps :mad and :median_absolute_deviation on the same value as :robust_sigma" do
      expect([described_class.resolve(:mad), described_class.resolve(:median_absolute_deviation)])
        .to(all(eq(described_class.resolve(:robust_sigma))))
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
