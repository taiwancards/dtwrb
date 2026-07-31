# frozen_string_literal: true

module DTW
  Error = Class.new(StandardError)

  InvalidSequenceError = Class.new(Error)

  DimensionMismatchError = Class.new(Error)

  EmptyInputError = Class.new(Error)

  UnknownStrategyError = Class.new(Error)
end
