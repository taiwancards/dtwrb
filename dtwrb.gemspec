# frozen_string_literal: true

require_relative "lib/dtwrb/version"

Gem::Specification.new do |spec|
  spec.name = "dtwrb"
  spec.version = DTW::VERSION
  spec.authors = ["Den Patin 丁丹旭"]
  spec.email = "hi@dpat.in"

  spec.summary = "Dynamic Time Warping, DBA barycenter averaging and robust dispersion for numeric sequences"
  spec.description = <<~DESCRIPTION.tr("\n", " ").strip
    Elastic alignment of numeric time series under Dynamic Time Warping with a Sakoe-Chiba, slanted
    or custom band constraint, DTW Barycenter Averaging (DBA) for computing a prototype sequence from
    a set of variable-length observations, approximate medoid selection, linear resampling and robust
    dispersion estimation via the scaled median absolute deviation. Pure Ruby, no dependencies.
    Pluggable local distance (Euclidean, Manhattan, Chebyshev, cosine) and central-tendency
    estimator (median, arithmetic mean).
  DESCRIPTION

  spec.homepage = "https://github.com/taiwancards/dtwrb"
  spec.license = "MIT"
  spec.required_ruby_version = ">= 3.4"

  spec.files = Dir["lib/**/*.rb"] + Dir["sig/**/*.rbs"] + %w[README.md CHANGELOG.md LICENSE CITATION.cff]
  spec.require_paths = ["lib"]

  spec.add_development_dependency "rake", "~> 13.4"
  spec.add_development_dependency "rbs", "~> 4.1"
  spec.add_development_dependency "rspec", "~> 3.13"

  spec.metadata = {
    "source_code_uri" => spec.homepage,
    "changelog_uri" => "#{spec.homepage}/blob/main/CHANGELOG.md",
    "bug_tracker_uri" => "#{spec.homepage}/issues",
    "rubygems_mfa_required" => "true"
  }
end
