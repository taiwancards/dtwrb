# frozen_string_literal: true

RSpec.describe DTW::Bands do
  describe DTW::Bands::SakoeChiba do
    it "scales the radius with the longer sequence" do
      expect(described_class.new(ratio: 0.25).radius(100, 100)).to(eq(25))
    end

    it "rounds the radius upwards" do
      expect(described_class.new(ratio: 0.1).radius(23, 23)).to(eq(3))
    end

    it "widens the radius so that unequal lengths stay reachable" do
      expect(described_class.new(ratio: 0.25).radius(10, 3)).to(eq(8))
    end

    it "never falls below the length difference plus one" do
      band = described_class.new(ratio: 0.0)
      expect(band.radius(40, 7)).to(eq(34))
    end

    it "keeps a positive radius for equal lengths and a zero ratio" do
      expect(described_class.new(ratio: 0.0).radius(9, 9)).to(eq(1))
    end

    it "is symmetric in its arguments" do
      band = described_class.new(ratio: 0.3)
      expect(band.radius(17, 5)).to(eq(band.radius(5, 17)))
    end

    it "rejects a negative ratio" do
      expect { described_class.new(ratio: -0.1) }.to(raise_error(ArgumentError, /non-negative/))
    end

    it "coerces the ratio to a Float" do
      expect(described_class.new(ratio: 1).ratio).to(eql(1.0))
    end

    it "compares equal by value" do
      expect(described_class.new(ratio: 0.2)).to(eq(described_class.new(ratio: 0.2)))
    end
  end

  describe DTW::Bands::Slanted do
    it "scales the radius with the longer sequence" do
      expect(described_class.new(ratio: 0.25).radius(100, 100)).to(eq(25))
    end

    it "keeps constraining when the lengths differ widely" do
      expect(described_class.new(ratio: 0.25).radius(40, 140)).to(eq(35))
    end

    it "stays far below the Sakoe-Chiba radius on such a pair" do
      slanted = described_class.new(ratio: 0.25).radius(40, 140)
      literal = DTW::Bands::SakoeChiba.new(ratio: 0.25).radius(40, 140)

      expect(slanted).to(be < literal)
    end

    it "widens only as far as consecutive rows need to overlap" do
      expect(described_class.new(ratio: 0.0).radius(40, 140)).to(eq(2))
    end

    it "follows the diagonal of the rectangle" do
      band = described_class.new(ratio: 0.0)

      expect(band.bounds(20, 40, 140)).to(eq([67, 70]))
    end

    it "starts at the first column and ends at the last" do
      band = described_class.new(ratio: 0.0)

      expect([band.bounds(1, 40, 140).first, band.bounds(40, 40, 140).last]).to(eq([-1, 142]))
    end

    it "rejects a negative ratio" do
      expect { described_class.new(ratio: -0.1) }.to(raise_error(ArgumentError, /non-negative/))
    end
  end

  describe DTW::Bands::Unconstrained do
    it "spans the whole cost grid" do
      expect(described_class.radius(12, 30)).to(eq(30))
    end
  end

  describe ".resolve" do
    it "reads a numeric value as a Sakoe-Chiba ratio" do
      expect(described_class.resolve(0.5)).to(eq(DTW::Bands::SakoeChiba.new(ratio: 0.5)))
    end

    it "maps nil to the unconstrained band" do
      expect(described_class.resolve(nil)).to(be(DTW::Bands::Unconstrained))
    end

    it "maps :unconstrained to the unconstrained band" do
      expect(described_class.resolve(:unconstrained)).to(be(DTW::Bands::Unconstrained))
    end

    it "maps :sakoe_chiba to the default band" do
      expect(described_class.resolve(:sakoe_chiba)).to(eq(described_class::DEFAULT))
    end

    it "maps :slanted to the slanted band" do
      expect(described_class.resolve(:slanted)).to(eq(described_class::SLANTED))
    end

    it "returns any object that responds to radius" do
      band = Class.new { def radius(*) = 3 }.new
      expect(described_class.resolve(band)).to(be(band))
    end

    it "raises for an unusable value" do
      expect { described_class.resolve("wide") }.to(raise_error(DTW::UnknownStrategyError, /unknown band/))
    end
  end

  describe "DEFAULT" do
    it "uses a quarter of the longer sequence" do
      expect(described_class::DEFAULT.ratio).to(eq(0.25))
    end
  end
end
