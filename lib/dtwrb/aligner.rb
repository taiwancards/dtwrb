# frozen_string_literal: true

module DTW
  class Aligner
    attr_reader :metric, :band

    def initialize(metric: Metrics::DEFAULT, band: Bands::DEFAULT)
      @metric = Metrics.resolve(metric)
      @band = Bands.resolve(band)
      freeze
    end

    def align(sequence_a, sequence_b)
      frames_a = Sequence.vectorize(sequence_a)
      frames_b = Sequence.vectorize(sequence_b)
      return Alignment::UNDEFINED if frames_a.empty? || frames_b.empty?

      grid = accumulate(frames_a, frames_b)
      cost = grid[frames_a.length][frames_b.length]
      return Alignment::UNDEFINED unless cost.finite?

      Alignment.new(path: backtrack(grid, frames_a.length, frames_b.length), cost: cost)
    end

    def distance(sequence_a, sequence_b) = align(sequence_a, sequence_b).distance

    private

    def accumulate(frames_a, frames_b)
      rows = frames_a.length
      columns = frames_b.length
      limits = window(rows, columns)
      grid = Array.new(rows + 1) { Array.new(columns + 1, Float::INFINITY) }
      grid[0][0] = 0.0

      row_index = 1
      while row_index <= rows
        frame = frames_a[row_index - 1]
        row = grid[row_index]
        previous_row = grid[row_index - 1]
        first, last = limits[row_index]
        column_index = first
        last_column = last

        while column_index <= last_column
          best = previous_row[column_index]
          left = row[column_index - 1]
          best = left if left < best
          diagonal = previous_row[column_index - 1]
          best = diagonal if diagonal < best
          row[column_index] = @metric.call(frame, frames_b[column_index - 1]) + best
          column_index += 1
        end

        row_index += 1
      end

      grid
    end

    def window(rows, columns)
      if @band.respond_to?(:bounds)
        Array.new(rows + 1) do |row|
          first, last = @band.bounds(row, rows, columns)
          [[1, first].max, [columns, last].min]
        end
      else
        radius = [@band.radius(rows, columns), (rows - columns).abs].max
        Array.new(rows + 1) { |row| [[1, row - radius].max, [columns, row + radius].min] }
      end
    end

    def backtrack(grid, rows, columns)
      path = []
      row_index = rows
      column_index = columns

      while row_index.positive? && column_index.positive?
        path << [row_index - 1, column_index - 1]
        diagonal = grid[row_index - 1][column_index - 1]
        upper = grid[row_index - 1][column_index]
        left = grid[row_index][column_index - 1]

        if diagonal <= upper && diagonal <= left
          row_index -= 1
          column_index -= 1
        elsif upper <= left
          row_index -= 1
        else
          column_index -= 1
        end
      end

      path.reverse!
      path.freeze
    end
  end
end
