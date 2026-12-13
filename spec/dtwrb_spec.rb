# frozen_string_literal: true

RSpec.describe DTW do
  let(:left) { [0.0, 1.0, 2.0, 3.0] }
  let(:right) { [0.0, 0.0, 1.0, 2.0, 3.0] }
  let(:sample) { [[0.0, 1.0, 2.0], [0.0, 1.0, 1.0, 2.0], [0.0, 0.0, 1.0, 2.0]] }

  describe "result types" do
    it "are Data value objects, frozen and compared by value" do
      results = [described_class.align(left, right), described_class.barycenter(sample), DTW::Sample.of(sample)]

      expect(results).to(all(be_a(Data).and(be_frozen)))
    end
  end

  describe "forwarding of every option at once" do
    let(:planar) do
      [
        [[3.0, 4.0], [1.0, 4.0], [0.0, 1.0], [2.0, 2.0], [3.0, 0.0], [4.0, 1.0]],
        [[1.0, 3.0], [0.0, 3.0], [4.0, 3.0], [2.0, 4.0], [2.0, 3.0], [2.0, 2.0]],
        [[2.0, 4.0], [1.0, 3.0], [3.0, 4.0], [0.0, 4.0]],
        [[3.0, 1.0], [1.0, 0.0], [2.0, 0.0], [3.0, 2.0], [4.0, 0.0]],
        [[1.0, 2.0], [4.0, 0.0], [4.0, 1.0]]
      ]
    end

    let(:aligner) { DTW::Aligner.new(metric: :chebyshev, band: 0.0) }

    it "reaches the aligner from .align" do
      expect(described_class.align(planar[0], planar[1], metric: :chebyshev, band: 0.0))
        .to(eq(aligner.align(planar[0], planar[1])))
    end

    it "reaches the aligner from .distance" do
      expect(described_class.distance(planar[0], planar[1], metric: :chebyshev, band: 0.0))
        .to(eq(aligner.distance(planar[0], planar[1])))
    end

    it "reaches the medoid from .medoid" do
      expected = DTW::Medoid.new(aligner: aligner, sample_size: 3).call(planar)

      expect(described_class.medoid(planar, metric: :chebyshev, band: 0.0, sample_size: 3)).to(be(expected))
    end

    it "reaches the averaging from .barycenter" do
      expected = DTW::BarycenterAveraging.new(aligner: aligner, iterations: 1).call(planar, length: 4)

      expect(described_class.barycenter(planar, length: 4, metric: :chebyshev, band: 0.0, iterations: 1)).to(
        eq(expected)
      )
    end
  end

  describe "default band" do
    let(:shifted) { [[1.0, 2.0, 3.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.0, 2.0, 3.0]] }
    let(:scattered) do
      [
        [2.0, 0.0, 2.0, 4.0, 1.0, 3.0, 0.0, 2.0],
        [4.0, 0.0, 1.0, 1.0, 1.0],
        [4.0, 2.0, 3.0, 4.0, 2.0, 0.0],
        [3.0, 3.0, 0.0, 0.0, 3.0, 3.0]
      ]
    end

    it "is the Sakoe-Chiba band at a ratio of 0.25 for .align and .distance" do
      expect([described_class.align(*shifted).cost, described_class.distance(*shifted)]).to(eq([12.0, 2.0]))
    end

    it "is the Sakoe-Chiba band at a ratio of 0.25 for .medoid" do
      expect(described_class.medoid(scattered)).to(be(scattered.first))
    end

    it "is the Sakoe-Chiba band at a ratio of 0.25 for .barycenter" do
      expect(described_class.barycenter(scattered, length: 5))
        .to(eq(DTW::BarycenterAveraging.new(aligner: DTW::Aligner.new(band: 0.25)).call(scattered, length: 5)))
      expect(described_class.barycenter(scattered, length: 5))
        .not_to(eq(DTW::BarycenterAveraging.new(aligner: DTW::Aligner.new(band: nil)).call(scattered, length: 5)))
    end
  end

  describe "VERSION" do
    it "follows semantic versioning" do
      expect(DTW::VERSION).to(match(/\A\d+\.\d+\.\d+\z/))
    end
  end

  describe ".align" do

    it "agrees with an explicitly constructed aligner" do
      expect(described_class.align(left, right)).to(eq(DTW::Aligner.new.align(left, right)))
    end

    it "forwards the metric" do
      expect(described_class.align(left, right, metric: :manhattan))
        .to(eq(DTW::Aligner.new(metric: :manhattan).align(left, right)))
    end

    it "forwards the band" do
      expect(described_class.align(left, right, band: :unconstrained))
        .to(eq(DTW::Aligner.new(band: :unconstrained).align(left, right)))
    end
  end

  describe ".distance" do
    it "returns the length-normalized warping cost" do
      expect(described_class.distance(left, right)).to(eq(described_class.align(left, right).distance))
    end

    it "vanishes for a sequence against itself" do
      expect(described_class.distance(left, left)).to(eq(0.0))
    end
  end

  describe ".medoid" do
    it "returns one of the given sequences" do
      expect(sample).to(include(be_equal(described_class.medoid(sample))))
    end

    it "forwards the sample size" do
      expect(described_class.medoid(sample, sample_size: 1)).to(be(sample.first))
    end
  end

  describe ".barycenter" do

    it "forwards the prototype length" do
      expect(described_class.barycenter(sample, length: 6).length).to(eq(6))
    end

    it "forwards the aggregator" do
      expect(described_class.barycenter(sample, length: 3, aggregator: :mean))
        .to(eq(DTW::BarycenterAveraging.new(aggregator: :mean).call(sample, length: 3)))
    end

    it "forwards the iteration count" do
      expect(described_class.barycenter(sample, length: 3, iterations: 1))
        .to(eq(DTW::BarycenterAveraging.new(iterations: 1).call(sample, length: 3)))
    end

    it "forwards the dispersion estimator" do
      expect(described_class.barycenter(sample, length: 3, dispersion: :standard_deviation))
        .to(eq(DTW::BarycenterAveraging.new(dispersion: :standard_deviation).call(sample, length: 3)))
    end

    it "forwards the metric to the aligner" do
      expected = DTW::BarycenterAveraging
        .new(aligner: DTW::Aligner.new(metric: :chebyshev))
        .call(sample, length: 3)

      expect(described_class.barycenter(sample, length: 3, metric: :chebyshev)).to(eq(expected))
    end
  end
end
