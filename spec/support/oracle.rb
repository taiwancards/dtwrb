# frozen_string_literal: true

module Oracle
  MOVES = {[1, 1] => "D", [1, 0] => "A", [0, 1] => "B"}.freeze

  RANKS = {"D" => 0, "B" => 1, "A" => 2}.freeze

  FIXTURES = File.expand_path("../fixtures", __dir__)

  LOCAL = {
    euclidean: -> (left, right) { Math.sqrt(left.zip(right).sum { |x, y| (x - y) ** 2 }) },
    manhattan: -> (left, right) { left.zip(right).sum { |x, y| (x - y).abs } },
    chebyshev: -> (left, right) { left.zip(right).map { |x, y| (x - y).abs }.max.to_f },
    cosine: lambda do |left, right|
      dot = left.zip(right).sum { |x, y| x * y }
      1.0 - (dot / Math.sqrt(left.sum { |x| x * x } * right.sum { |y| y * y }))
    end
  }.freeze

  ItakuraBand = Data.define do
    def radius(rows, columns) = [rows, columns].max

    def bounds(row, rows, columns)
      admitted = (0...columns).select { |column| Oracle.itakura?(row - 1, column, rows, columns) }
      admitted.empty? ? [1, 0] : [admitted.first + 1, admitted.last + 1]
    end
  end

  RadiusBand = Data.define(:width) do
    def radius(_rows, _columns) = width
  end

  module_function

  def fixture(name) = JSON.parse(File.read(File.join(FIXTURES, name)))

  def itakura?(row, column, rows, columns)
    [
      column <= 2 * row,
      row <= (2 * column) + 1,
      row >= rows - (2 * columns) + (2 * column),
      column > columns - (2 * rows) + (2 * row)
    ].all?
  end

  def band(spec)
    case spec.fetch("kind")
    when "unconstrained"
      :unconstrained
    when "sakoe_chiba"
      DTW::Bands::SakoeChiba.new(ratio: spec.fetch("ratio"))
    when "slanted"
      DTW::Bands::Slanted.new(ratio: spec.fetch("ratio"))
    when "radius"
      RadiusBand.new(width: spec.fetch("radius"))
    when "itakura"
      ItakuraBand.new
    end
  end

  def admissible(spec)
    case spec.fetch("kind")
    when "unconstrained"
      -> (_row, _column, _rows, _columns) { true }
    when "sakoe_chiba"
      lambda do |row, column, rows, columns|
        width = [(spec.fetch("ratio") * [rows, columns].max).ceil, (rows - columns).abs + 1].max
        (row - column).abs <= width
      end

    when "slanted"
      lambda do |row, column, rows, columns|
        next true if rows < 2 || columns < 2

        width = [(spec.fetch("ratio") * [rows, columns].max).ceil, Rational(columns - 1, 2 * (rows - 1)).ceil, 1].max
        (column - Rational(row * (columns - 1), rows - 1)).abs <= width
      end

    when "radius"
      -> (row, column, rows, columns) { (row - column).abs <= [spec.fetch("radius"), (rows - columns).abs].max }
    when "itakura"
      -> (row, column, rows, columns) { itakura?(row, column, rows, columns) }
    end
  end

  def moves(path) = path
    .each_cons(2)
    .map { |(row, column), (next_row, next_column)| MOVES.fetch([next_row - row, next_column - column]) }
    .join

  def frames(sequence) = sequence.map { |frame| frame.is_a?(Array) ? frame : [frame] }

  def optimum(sequence_a, sequence_b, local:, admissible:)
    frames_a = frames(sequence_a)
    frames_b = frames(sequence_b)
    rows = frames_a.length
    columns = frames_b.length
    allowed = Array.new(rows) { |row| Array.new(columns) { |column| admissible.call(row, column, rows, columns) } }
    costs = Array.new(rows) { |row| Array.new(columns) { |column| local.call(frames_a[row], frames_b[column]) } }
    best = nil
    trail = []

    walk = lambda do |row, column, total|
      return unless allowed[row][column]

      total += costs[row][column]
      if row == rows - 1 && column == columns - 1
        key = trail.reverse.map { |move| RANKS.fetch(move) }
        if best.nil? || total < best[0] || (total == best[0] && (key <=> best[1]).negative?)
          best = [total, key, trail.dup]
        end

        return
      end

      MOVES.each do |(down, right), move|
        next if row + down >= rows || column + right >= columns

        trail.push(move)
        walk.call(row + down, column + right, total)
        trail.pop
      end
    end

    walk.call(0, 0, 0.0)
    return if best.nil?

    path = best[2].each_with_object([[0, 0]]) do |move, cells|
      down, right = MOVES.key(move)
      cells << [cells.last[0] + down, cells.last[1] + right]
    end

    {cost: best[0], path: path, distance: best[0] / path.length}
  end

  def path_cost(sequence_a, sequence_b, path, local)
    frames_a = frames(sequence_a)
    frames_b = frames(sequence_b)
    path.sum { |row, column| local.call(frames_a[row], frames_b[column]) }
  end

  def resample(frames, length)
    return Array.new(length) { frames.first.map(&:to_f) } if frames.length == 1 || length == 1

    Array.new(length) do |index|
      position = Rational(index * (frames.length - 1), length - 1)
      lower = position.floor
      upper = [lower + 1, frames.length - 1].min
      fraction = position - lower
      frames[lower]
        .each_index
        .map { |axis| (frames[lower][axis] * (1 - fraction)) + (frames[upper][axis] * fraction) }
        .map(&:to_f)
    end
  end

  def mean(values) = values.sum / values.length

  def median(values)
    sorted = values.sort
    middle = sorted.length / 2
    sorted.length.odd? ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2.0
  end

  def barycenter_step(sequences, length:, aggregate:, admissible:, local: LOCAL.fetch(:euclidean))
    observations = sequences.map { |sequence| frames(sequence) }
    totals = observations.map do |candidate|
      observations.sum { |other| optimum(candidate, other, local: local, admissible: admissible).fetch(:distance) }
    end

    center = resample(observations[totals.index(totals.min)], length)
    associations = Array.new(length) { [] }
    observations.each do |frames|
      optimum(center, frames, local: local, admissible: admissible).fetch(:path).each do |index, frame_index|
        associations[index] << frames[frame_index]
      end
    end

    associations.each_with_index.map do |values, index|
      values.empty? ? center[index] : values.transpose.map { |column| aggregate.call(column) }
    end
  end
end
