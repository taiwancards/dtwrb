import json
import math
import sys
from importlib.metadata import version
from pathlib import Path

import numpy
from dtw import dtw
from dtw.window import itakuraWindow

if sys.version_info < (3, 14):
    sys.exit("Python 3.14 or later is required")

HERE = Path(__file__).resolve().parent
METRICS = {
    "euclidean": "euclidean",
    "manhattan": "cityblock",
    "chebyshev": "chebyshev",
    "cosine": "cosine",
}
RATIOS = [0.0, 0.05, 0.1, 0.25, 0.5]
LENGTHS = [1, 2, 3, 4, 5, 6, 8, 10, 13, 17, 21, 27, 34, 40]
MOVES = {(1, 1): "D", (1, 0): "A", (0, 1): "B"}
NAMED_SLANTED = [
    (
        [2.0, 0.0, 1.0, 3.0, 0.0, 0.0, 0.0, 1.0],
        [1.0, 3.0, 2.0, 3.0, 1.0, 1.0, 2.0, 1.0, 3.0, 2.0, 0.0, 0.0, 0.0, 1.0, 3.0]
        + [2.0, 0.0, 2.0, 1.0, 2.0, 2.0, 2.0, 2.0, 3.0, 0.0, 1.0, 3.0, 2.0, 1.0, 0.0],
    ),
]
NAMED_TIES = [
    ([2.0, 2.0, 1.0], [0.0, 2.0]),
    ([0.0, 1.0, 0.0], [1.0, 0.0, 1.0]),
    ([0.0, 2.0, 0.0], [0.0, 1.0, 0.0, 2.0]),
]


def sakoe_chiba_radius(ratio, n, m):
    return max(math.ceil(ratio * max(n, m)), abs(n - m) + 1)


def slanted_radius(ratio, n, m):
    reachable = 1 if n < 2 or m < 2 else max(-(-(m - 1) // (2 * (n - 1))), 1)
    return max(math.ceil(ratio * max(n, m)), reachable)


def window(band, n, m):
    kind = band["kind"]
    if kind == "unconstrained":
        return None, {}
    if kind == "sakoe_chiba":
        return "sakoechiba", {"window_size": sakoe_chiba_radius(band["ratio"], n, m)}
    if kind == "radius":
        return "sakoechiba", {"window_size": max(band["radius"], abs(n - m))}
    if kind == "slanted":
        if n < 2 or m < 2:
            return None, {}
        return "slantedband", {"window_size": slanted_radius(band["ratio"], n, m)}
    if kind == "itakura":
        return "itakura", {}
    raise ValueError(kind)


def ties_on_path(alignment, index1, index2):
    cost = alignment.costMatrix
    local = alignment.localCostMatrix
    count = 0
    for i, j in zip(index1[1:], index2[1:]):
        sums = [
            cost[p, q] + local[i, j]
            for p, q in ((i - 1, j - 1), (i, j - 1), (i - 1, j))
            if p >= 0 and q >= 0 and not numpy.isnan(cost[p, q])
        ]
        best = min(sums)
        if sum(1 for value in sums if value == best) > 1:
            count += 1
    return count


def reference(a, b, metric, band):
    x = numpy.array(a, dtype=float).reshape(len(a), -1)
    y = numpy.array(b, dtype=float).reshape(len(b), -1)
    window_type, window_args = window(band, len(a), len(b))
    try:
        alignment = dtw(
            x,
            y,
            dist_method=METRICS[metric],
            step_pattern="symmetric1",
            window_type=window_type,
            window_args=window_args,
            keep_internals=True,
        )
    except ValueError:
        return {"band": band, "cost": None, "distance": None, "path": None, "ties": 0}
    index1 = [int(value) for value in alignment.index1]
    index2 = [int(value) for value in alignment.index2]
    moves = "".join(
        MOVES[(index1[k + 1] - index1[k], index2[k + 1] - index2[k])]
        for k in range(len(index1) - 1)
    )
    return {
        "band": band,
        "cost": float(alignment.distance),
        "distance": float(alignment.distance) / len(index1),
        "path": moves,
        "ties": ties_on_path(alignment, index1, index2),
    }


def itakura_usable(n, m):
    corners = itakuraWindow(numpy.array([0, n - 1]), numpy.array([0, m - 1]), n, m)
    return bool(corners[0]) or not bool(corners[1])


def bands(rng, n, m):
    chosen = [
        {"kind": "unconstrained"},
        {"kind": "sakoe_chiba", "ratio": float(rng.choice(RATIOS))},
        {"kind": "slanted", "ratio": float(rng.choice(RATIOS))},
        {"kind": "radius", "radius": int(rng.integers(0, 6))},
    ]
    if itakura_usable(n, m):
        chosen.append({"kind": "itakura"})
    return chosen


def sequence(values, dimension):
    if dimension == 1:
        return [value[0] for value in values]
    return values


def case(rng, n, m, dimension, metric, draw):
    a = sequence(draw(n, dimension), dimension)
    b = sequence(draw(m, dimension), dimension)
    return {
        "a": a,
        "b": b,
        "metric": metric,
        "results": [reference(a, b, metric, band) for band in bands(rng, n, m)],
    }


def random_family(seed, count):
    rng = numpy.random.default_rng(seed)

    def draw(length, dimension):
        return [
            [round(float(v), 6) for v in rng.uniform(-3.0, 3.0, dimension)]
            for _ in range(length)
        ]

    cases = [
        {
            "a": a,
            "b": b,
            "metric": "manhattan",
            "results": [
                reference(a, b, "manhattan", {"kind": "slanted", "ratio": 0.0})
            ],
        }
        for a, b in NAMED_SLANTED
    ]
    names = list(METRICS)
    for index in range(count - len(cases)):
        dimension = int(rng.integers(1, 5))
        metric = names[index % len(names)]
        if metric == "cosine" and dimension == 1:
            dimension = 2
        n = int(rng.choice(LENGTHS))
        m = int(rng.choice(LENGTHS))
        cases.append(case(rng, n, m, dimension, metric, draw))
    return cases


def explicit(rng, a, b):
    return {
        "a": a,
        "b": b,
        "metric": "manhattan",
        "results": [
            reference(a, b, "manhattan", band) for band in bands(rng, len(a), len(b))
        ],
    }


def ties_family(seed, count):
    rng = numpy.random.default_rng(seed)

    def draw(length, dimension):
        return [
            [float(v) for v in rng.integers(0, 4, dimension)] for _ in range(length)
        ]

    cases = [explicit(rng, a, b) for a, b in NAMED_TIES]
    names = ["manhattan", "euclidean", "chebyshev"]
    for index in range(count - len(cases)):
        dimension = int(rng.integers(1, 3))
        cases.append(
            case(
                rng,
                int(rng.integers(1, 9)),
                int(rng.integers(1, 9)),
                dimension,
                names[index % len(names)],
                draw,
            )
        )
    return cases


def write(name, cases):
    document = {
        "generator": {
            "python": sys.version.split()[0],
            "dtw-python": version("dtw-python"),
            "numpy": version("numpy"),
            "scipy": version("scipy"),
            "step_pattern": "symmetric1",
        },
        "cases": cases,
    }
    (HERE / f"{name}.json").write_text(
        json.dumps(document, ensure_ascii=False, separators=(",", ":")) + "\n"
    )


write("random", random_family(20261213, 240))
write("ties", ties_family(1978, 160))
