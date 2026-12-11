"""Exact area-ratio checks in the reference triangle (0,0), (1,0), (0,1)."""
import json
import sys
from fractions import Fraction
from itertools import combinations
from math import lcm
from pathlib import Path


def read_points(path):
    data = json.loads(Path(path).read_bytes())
    return [(Fraction(x), Fraction(y)) for x, y in data["points"]]


def exact(points, size=13):
    if len(points) != size or len(set(points)) != size:
        raise ValueError("Incorrect point count or repeated point")
    if any(min(x, y) < 0 or x + y > 1 for x, y in points):
        raise ValueError("Point outside the closed reference triangle")
    values = []
    for i, j, k in combinations(range(size), 3):
        (x, y), (a, b), (c, d) = (points[v] for v in (i, j, k))
        values.append((abs((a-x)*(d-y)-(b-y)*(c-x)), (i, j, k)))
    return sorted(values)


def integer_check(points):
    den = lcm(*(v.denominator for p in points for v in p))
    p = [(int(x*den), int(y*den)) for x, y in points]
    vals = [abs(x*(v-q)+u*(q-y)+z*(y-v))
            for (x, y), (u, v), (z, q) in combinations(p, 3)]
    return Fraction(min(vals), den**2)


def selftest():
    triangle = [(0, 0), (1, 0), (0, 1)]
    assert exact(triangle, 3)[0][0] == 1
    assert exact([(0, 0), (Fraction(1, 2), 0), (1, 0)], 3)[0][0] == 0
    for extra in ((1, 1), (0, 0)):
        try:
            exact(triangle + [extra], 4)
        except ValueError:
            continue
        raise AssertionError("Invalid fixture accepted")


if __name__ == "__main__":
    selftest()
    for filename in sys.argv[1:] or ["seeds/triangle-13.json"]:
        points = read_points(filename)
        values = exact(points)
        assert len(values) == 286 and values[0][0] == integer_check(points)
        data = json.loads(Path(filename).read_bytes())
        if isinstance(data.get("value"), dict) and "fraction" in data["value"]:
            assert values[0][0] == Fraction(data["value"]["fraction"])
        print(filename, "286 triples; minimum", values[0], "approx", float(values[0][0]))
