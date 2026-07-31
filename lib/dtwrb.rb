# frozen_string_literal: true

require_relative "dtwrb/version"
require_relative "dtwrb/errors"
require_relative "dtwrb/resolver"
require_relative "dtwrb/sequence"
require_relative "dtwrb/sample"
require_relative "dtwrb/statistics"
require_relative "dtwrb/metrics"
require_relative "dtwrb/bands"
require_relative "dtwrb/alignment"
require_relative "dtwrb/aligner"
require_relative "dtwrb/resampler"
require_relative "dtwrb/medoid"
require_relative "dtwrb/barycenter"
require_relative "dtwrb/barycenter_averaging"

module DTW
  module_function

  def align(sequence_a, sequence_b, metric: Metrics::DEFAULT, band: Bands::DEFAULT)
    Aligner.new(metric: metric, band: band).align(sequence_a, sequence_b)
  end

  def distance(sequence_a, sequence_b, metric: Metrics::DEFAULT, band: Bands::DEFAULT)
    Aligner.new(metric: metric, band: band).distance(sequence_a, sequence_b)
  end

  def medoid(sequences, metric: Metrics::DEFAULT, band: Bands::DEFAULT, sample_size: Medoid::DEFAULT_SAMPLE_SIZE)
    Medoid.new(aligner: Aligner.new(metric: metric, band: band), sample_size: sample_size).call(sequences)
  end

  def barycenter(sequences, length: nil, metric: Metrics::DEFAULT, band: Bands::DEFAULT, **options)
    averaging = BarycenterAveraging.new(aligner: Aligner.new(metric: metric, band: band), **options)
    averaging.call(sequences, length: length)
  end
end
