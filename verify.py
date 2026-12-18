"""Validate a finite obstruction for the specific two-mode example in (19)."""

import json
import sys
from pathlib import Path
from functools import lru_cache
from math import factorial
from flint import arb, arb_poly, ctx
from jet import matrix, candidate

ctx.prec = 768


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


@lru_cache(None)
def determinant(n):
    b, M = candidate(n)
    require(b[0][0] > 0 and b[1][0] < 0, "base point")
    return M.det()


def check(data):
    keys = {"profile", "rho", "order", "decimal_power", "lower", "upper"}
    require(type(data) is dict and set(data) == keys, "schema")
    require(all(type(data[k]) is int for k in keys - {"rho"}), "integer fields")
    require(
        data["profile"] == 19
        and data["rho"] == [1, 2]
        and all(type(x) is int for x in data["rho"]),
        "instance",
    )
    n = data["order"]
    power = data["decimal_power"]
    a, b = data["lower"], data["upper"]
    require(1 <= n <= 16 and 0 <= power <= 1000, "degree or scale")
    require(-100 <= a < b <= 100 and a * b > 0, "interval excluding zero")
    scaled = determinant(n) * 10**power
    require(a < scaled and scaled < b, "determinant enclosure")
    return scaled


def negatives(data):
    for i, change in enumerate(
        [
            {"profile": 14},
            {"rho": [2, 1]},
            {"order": True},
            {"order": 17},
            {"upper": 1},
            {"lower": -7},
            {"lower": 7, "upper": 8},
            {"decimal_power": 564},
            {"order": 3},
            {"extra": 0},
        ]
    ):
        try:
            check({**data, **change})
        except ValueError as e:
            print("reject", i + 1, e)
        else:
            raise ArithmeticError("false certificate accepted")
    # A translation-invariant control B = exp(z+w)+exp(2z+2w).
    m = 7
    control = [
        arb_poly(
            [
                arb(1 + 2 ** (i + j)) / (factorial(i) * factorial(j))
                for j in range(m + 1 - i)
            ]
        )
        for i in range(m + 1)
    ]
    det = matrix(control, 3).det()
    require(det.contains(0), "a linear integral must survive")
    print("translation control: determinant contains zero")


if __name__ == "__main__":
    data = json.loads(
        Path(sys.argv[1] if len(sys.argv) > 1 else "certificate.json").read_text()
    )
    print("order", data["order"], "dimension", data["order"] + 1)
    print("scaled by ten to the power", data["decimal_power"], check(data).str(50))
    if len(sys.argv) == 1:
        negatives(data)
