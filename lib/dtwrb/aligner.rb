# frozen_string_literal: true

module DTW
  class Aligner
    DIAGONAL = 0

    LEFT = 1

    UPPER = 2

    private_constant :DIAGONAL, :LEFT, :UPPER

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

      grid, steps = accumulate(frames_a, frames_b)
      cost = grid[frames_a.length][frames_b.length]
      return Alignment::UNDEFINED unless cost.finite?

      Alignment.new(path: backtrack(steps, frames_a.length, frames_b.length), cost: cost)
    end

    def distance(sequence_a, sequence_b) = align(sequence_a, sequence_b).distance

    private

    def accumulate(frames_a, frames_b)
      rows = frames_a.length
      columns = frames_b.length
      limits = window(rows, columns)
      grid = Array.new(rows + 1) { Array.new(columns + 1, Float::INFINITY) }
      steps = Array.new(rows + 1) { Array.new(columns + 1, DIAGONAL) }
      grid[0][0] = 0.0

      row_index = 1
      while row_index <= rows
        frame = frames_a[row_index - 1]
        row = grid[row_index]
        previous_row = grid[row_index - 1]
        step_row = steps[row_index]
        first, last = limits[row_index]
        column_index = first
        last_column = last

        while column_index <= last_column
          local = @metric.call(frame, frames_b[column_index - 1])
          best = previous_row[column_index - 1] + local
          step = DIAGONAL
          candidate = row[column_index - 1] + local
          if candidate < best
            best = candidate
            step = LEFT
          end

          candidate = previous_row[column_index] + local
          if candidate < best
            best = candidate
            step = UPPER
          end

          row[column_index] = best
          step_row[column_index] = step
          column_index += 1
        end

        row_index += 1
      end

      [grid, steps]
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

    def backtrack(steps, rows, columns)
      path = []
      row_index = rows
      column_index = columns

      while row_index.positive? && column_index.positive?
        path << [row_index - 1, column_index - 1]
        step = steps[row_index][column_index]
        row_index -= 1 unless step == LEFT
        column_index -= 1 unless step == UPPER
      end

      path.reverse!
      path.freeze
    end
  end
end
