import json
import sys
import time
from importlib.metadata import version

import numpy
from dtaidistance import dtw as dtai
from dtaidistance import dtw_ndim
from dtw import dtw, symmetric1

if sys.version_info < (3, 14):
    sys.exit("Python 3.14 or later is required")

PACKAGES = ["dtw-python", "dtaidistance", "numpy", "scipy"]


def prepare(case):
    a = numpy.ascontiguousarray(case["a"], dtype=numpy.float64)
    b = numpy.ascontiguousarray(case["b"], dtype=numpy.float64)
    radius = case["radius"]
    if radius is None:
        window = {}
        dtai_window = None
    else:
        window = {"window_type": "sakoechiba", "window_args": {"window_size": radius}}
        dtai_window = radius + 1 if len(a) == len(b) else False
    return a, b, window, dtai_window


def run_dtw_python(a, b, window, _dtai_window):
    alignment = dtw(
        a,
        b,
        dist_method="euclidean",
        step_pattern=symmetric1,
        keep_internals=False,
        **window,
    )
    return alignment.distance, alignment.index1, alignment.index2


def run_dtaidistance(a, b, _window, dtai_window):
    if a.ndim == 1:
        cost = dtai.distance_fast(a, b, window=dtai_window, inner_dist="euclidean", use_pruning=False)
    else:
        cost = dtw_ndim.distance_fast(a, b, window=dtai_window, inner_dist="euclidean", use_pruning=False)
    return cost, None, None


TOOLS = {"dtw-python": run_dtw_python, "dtaidistance": run_dtaidistance}


def emit(payload):
    sys.stdout.write(json.dumps(payload) + "\n")
    sys.stdout.flush()


def handle(request, prepared):
    a, b, window, dtai_window = prepared[request["case"]]
    tool = request["tool"]
    if tool == "dtaidistance" and dtai_window is False:
        return {"skipped": "window"}
    run = TOOLS[tool]
    iterations = request["iterations"]
    started = time.perf_counter()
    for _ in range(iterations):
        result = run(a, b, window, dtai_window)
    seconds = time.perf_counter() - started
    reply = {"seconds": seconds, "cost": float(result[0])}
    if request.get("path") and result[1] is not None:
        reply["path"] = [[int(i), int(j)] for i, j in zip(result[1], result[2])]
    return reply


def main():
    with open(sys.argv[1], encoding="utf-8") as file:
        cases = json.load(file)
    prepared = [prepare(case) for case in cases]
    emit(
        {
            "python": sys.version.split()[0],
            "packages": {name: version(name) for name in PACKAGES},
            "dtaidistance_c": dtai.dtw_cc is not None,
        }
    )
    for line in sys.stdin:
        request = json.loads(line)
        if request.get("quit"):
            break
        emit(handle(request, prepared))


main()
