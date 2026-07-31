# frozen_string_literal: true

RSpec.describe DTW::Barycenter do
  subject(:barycenter) do
    described_class.new(center: [[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]], dispersion: [[0.1, 0.2]] * 3, count: 9)
  end

  describe "#length" do
    it "counts the frames of the prototype" do
      expect(barycenter.length).to(eq(3))
    end
  end

  describe "#dimension" do
    it "reads the width of a vector frame" do
      expect(barycenter.dimension).to(eq(2))
    end

    it "reports one for a scalar prototype" do
      expect(described_class.new(center: [1.0, 2.0], dispersion: [0.0, 0.0], count: 2).dimension).to(eq(1))
    end
  end

  describe "#scalar?" do
    it "is false for vector frames" do
      expect(barycenter).not_to(be_scalar)
    end

    it "is true for scalar frames" do
      expect(described_class.new(center: [1.0], dispersion: [0.0], count: 1)).to(be_scalar)
    end
  end

  describe "value semantics" do
    it "compares equal by member" do
      expect(barycenter).to(eq(barycenter.with))
    end

    it "is frozen" do
      expect(barycenter).to(be_frozen)
    end

    it "exposes its members as a Hash" do
      expect(barycenter.to_h.keys).to(eq(%i[center dispersion count]))
    end
  end
end
