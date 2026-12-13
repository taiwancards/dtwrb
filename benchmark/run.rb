# frozen_string_literal: true

require "etc"
require "json"
require "open3"
require "tmpdir"

require_relative "../lib/dtwrb"

module DTWBenchmark
  SEED = 20_261_213

  SIZES = [[50, 50], [200, 180], [1000, 1000]].freeze

  DIMENSIONS = [1, 13].freeze

  RATIOS = [nil, 0.1].freeze

  ROUNDS = Integer(ENV.fetch("ROUNDS", "21"))

  BATCH_SECONDS = 0.05

  TOOLS = %w[dtwrb dtw-python dtaidistance].freeze

  PYTHON = [
    "uv",
    "run",
    "--no-project",
    "--python",
    "3.14",
    "--with",
    "dtw-python==1.9.0",
    "--with",
    "dtaidistance==2.5.1",
    "--with",
    "numpy==2.5.5",
    "--with",
    "scipy==1.18.1",
    "python",
    "-I",
    File.join(__dir__, "python_worker.py")
  ].freeze

  module_function

  def cases
    random = Random.new(SEED)
    SIZES.product(DIMENSIONS, RATIOS).map do |(rows, columns), dimension, ratio|
      {
        "rows" => rows,
        "columns" => columns,
        "dimension" => dimension,
        "ratio" => ratio,
        "radius" => ratio && DTW::Bands::SakoeChiba.new(ratio: ratio).radius(rows, columns),
        "a" => sequence(random, rows, dimension),
        "b" => sequence(random, columns, dimension)
      }
    end
  end

  def sequence(random, length, dimension)
    Array.new(length) do
      frame = Array.new(dimension) { (random.rand(-3.0..3.0)).round(6) }
      dimension == 1 ? frame.first : frame
    end
  end

  def clock = Process.clock_gettime(Process::CLOCK_MONOTONIC)

  def load_average
    text = File.exist?("/proc/loadavg") ? File.read("/proc/loadavg") : IO.popen(%w[sysctl -n vm.loadavg], &:read)
    Float(text.scan(/\d+\.\d+/).first)
  end

  def median(values)
    sorted = values.sort
    middle = sorted.length / 2
    sorted.length.odd? ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2.0
  end

  class RubyWorker
    def initialize(cases)
      @cases = cases
      @aligners = cases.map { |example| DTW::Aligner.new(band: example["ratio"] || :unconstrained) }
    end

    def call(index, iterations, path: false)
      example = @cases[index]
      aligner = @aligners[index]
      alignment = nil
      started = DTWBenchmark.clock
      iterations.times { alignment = aligner.align(example["a"], example["b"]) }
      reply = {"seconds" => DTWBenchmark.clock - started, "cost" => alignment.cost}
      reply["path"] = alignment.path if path
      reply
    end
  end

  class PythonWorker
    attr_reader :versions

    def initialize(cases_path)
      @input, @output, @thread = Open3.popen2(*PYTHON, cases_path)
      @versions = JSON.parse(@output.gets)
    end

    def call(index, iterations, tool:, path: false)
      @input.puts(JSON.generate({"case" => index, "tool" => tool, "iterations" => iterations, "path" => path}))
      JSON.parse(@output.gets)
    end

    def close
      @input.puts(JSON.generate({"quit" => true}))
      @input.close
      @thread.value
    end
  end

  def run
    examples = cases
    Dir.mktmpdir do |directory|
      cases_path = File.join(directory, "cases.json")
      File.write(cases_path, JSON.generate(examples))
      ruby = RubyWorker.new(examples)
      python = PythonWorker.new(cases_path)
      begin
        measure(examples, ruby, python)
      ensure
        python.close
      end
    end
  end

  def measure(examples, ruby, python)
    invoke = lambda do |tool, index, iterations, path = false|
      tool == "dtwrb" ? ruby.call(index, iterations, path: path) : python.call(
        index,
        iterations,
        tool: tool,
        path: path
      )
    end

    reference = {}
    iterations = {}
    examples.each_index do |index|
      TOOLS.each do |tool|
        first = invoke.call(tool, index, 1, true)
        next if first["skipped"]

        reference[[tool, index]] = first
        3.times { invoke.call(tool, index, 1) }
        single = invoke.call(tool, index, 1)["seconds"]
        iterations[[tool, index]] = [(BATCH_SECONDS / single).ceil, 1].max
      end
    end

    timings = Hash.new { |hash, key| hash[key] = [] }
    loads = []
    ROUNDS.times do |round|
      loads << load_average
      examples.each_index do |index|
        TOOLS.rotate(round % TOOLS.length).each do |tool|
          count = iterations[[tool, index]]
          next unless count

          timings[[tool, index]] << (invoke.call(tool, index, count)["seconds"] / count)
        end
      end
    end

    loads << load_average

    report(examples, reference, timings, loads, python.versions)
  end

  def relative(actual, expected) = (actual - expected).abs / [1.0, expected.abs].max

  def format_time(seconds)
    return "—" unless seconds

    seconds >= 1e-3 ? format("%.2f ms", seconds * 1e3) : format("%.1f µs", seconds * 1e6)
  end

  def format_ratio(numerator, denominator)
    return "—" unless numerator && denominator

    format("%.1f×", numerator / denominator)
  end

  def format_difference(value) = value.zero? ? "0" : format("%.1e", value)

  def report(examples, reference, timings, loads, versions)
    puts(
      "Ruby #{RUBY_VERSION}, YJIT #{defined?(RubyVM::YJIT) && RubyVM::YJIT.enabled? ? "on" : "off"}, dtwrb #{DTW::VERSION}"
    )
    puts(
      "Python #{versions["python"]}, #{versions["packages"].map { |name, value| "#{name} #{value}" }.join(", ")}, dtaidistance C core: #{versions["dtaidistance_c"]}"
    )
    puts(
      "#{Etc.nprocessors} logical CPUs, #{ROUNDS} interleaved rounds, batches of at least #{(BATCH_SECONDS * 1e3).round} ms"
    )
    puts(format("1-minute load average: min %.2f, median %.2f, max %.2f", loads.min, median(loads), loads.max))
    puts
    puts(
      "| n × m | D | Band | dtwrb | dtw-python | dtaidistance | dtwrb / dtw-python | dtwrb / dtaidistance | Cost Δ dtw-python | Path = dtw-python | Cost Δ dtaidistance |"
    )
    puts("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    examples.each_with_index do |example, index|
      ours, theirs, c_core = TOOLS.map { |tool|
        timings[[tool, index]].then { |values| values.empty? ? nil : median(values) }
      }
      base = reference[["dtwrb", index]]
      python = reference[["dtw-python", index]]
      dtai = reference[["dtaidistance", index]]
      band = example["ratio"] ? "Sakoe–Chiba #{(example["ratio"] * 100).round} % (r = #{example["radius"]})" : "none"
      cells = [
        "#{example["rows"]} × #{example["columns"]}",
        example["dimension"],
        band,
        format_time(ours),
        format_time(theirs),
        format_time(c_core),
        format_ratio(ours, theirs),
        format_ratio(ours, c_core),
        format_difference(relative(base["cost"], python["cost"])),
        base["path"] == python["path"] ? "yes" : "no",
        dtai ? format_difference(relative(base["cost"], dtai["cost"])) : "—"
      ]
      puts("| #{cells.join(" | ")} |")
    end
  end
end

DTWBenchmark.run
