# frozen_string_literal: true

RSpec.describe DTW::Alignment do
  subject(:alignment) { described_class.new(path: [[0, 0], [1, 0], [1, 1]], cost: 6.0) }

  describe "#steps" do
    it "counts the cells on the warping path" do
      expect(alignment.steps).to(eq(3))
    end
  end

  describe "#distance" do
    it "normalizes the accumulated cost by the path length" do
      expect(alignment.distance).to(eq(2.0))
    end

    it "returns the accumulated cost when the path is empty" do
      expect(described_class.new(path: [], cost: 5.0).distance).to(eq(5.0))
    end
  end

  describe "#undefined?" do
    it "is false for a populated path" do
      expect(alignment).not_to(be_undefined)
    end

    it "is true for an empty path" do
      expect(described_class.new(path: [], cost: Float::INFINITY)).to(be_undefined)
    end
  end

  describe "#to_a" do
    it "exposes the warping path" do
      expect(alignment.to_a).to(eq([[0, 0], [1, 0], [1, 1]]))
    end
  end

  describe "UNDEFINED" do
    it "carries an infinite cost" do
      expect(described_class::UNDEFINED.cost).to(eq(Float::INFINITY))
    end

    it "carries an infinite distance" do
      expect(described_class::UNDEFINED.distance).to(eq(Float::INFINITY))
    end

    it "carries an empty path" do
      expect(described_class::UNDEFINED.path).to(be_empty)
    end
  end

  describe "value semantics" do
    it "compares equal by member" do
      expect(alignment).to(eq(described_class.new(path: [[0, 0], [1, 0], [1, 1]], cost: 6.0)))
    end

    it "is frozen" do
      expect(alignment).to(be_frozen)
    end

    it "derives a copy with replaced members" do
      expect(alignment.with(cost: 3.0).distance).to(eq(1.0))
    end
  end
end
