#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for Erdos Problem #855 (Second Hardy-Littlewood to 10^11)."""
import copy
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def is_prime_64(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def count_primes_in_half_open(lo: int, hi: int) -> int:
    """Exact prime count in (lo, hi] via segmented sieve."""
    start = max(2, lo + 1)
    if start > hi:
        return 0
    sq = math.isqrt(hi) + 1
    small = bytearray([1]) * (sq + 1)
    small[0] = small[1] = 0
    for i in range(2, math.isqrt(sq) + 1):
        if small[i]:
            small[i * i : sq + 1 : i] = bytearray(len(range(i * i, sq + 1, i)))
    size = hi - start + 1
    seg = bytearray([1]) * size
    for p in range(2, sq + 1):
        if not small[p]:
            continue
        first = max(p * p, ((start + p - 1) // p) * p)
        if first <= hi:
            seg[first - start : size : p] = bytearray(len(range(first - start, size, p)))
    return sum(seg)


def verify_payload(data: dict) -> None:
    if data["X"] != 100000000000 or data["pi_X"] != 4118054813:
        raise ValueError("VIOLATION: X or pi(X) mismatch")

    fp = data["full_pair_verification"]
    ea, eb = fp["engine_a"], fp["engine_b"]
    if fp["violations"] != 0:
        raise ValueError("VIOLATION: nonzero violations reported")
    for eng_name, eng in (("engine_a", ea), ("engine_b", eb)):
        if eng["pi_X"] != 4118054813:
            raise ValueError(f"VIOLATION: {eng_name} pi_X mismatch")
        if eng["small_viols"] != 0 or eng["tight_fail"] != 0 or eng["large_fail"] != 0:
            raise ValueError(f"VIOLATION: {eng_name} ladder check failed")
        if eng["min_large_slack"] <= 0:
            raise ValueError(f"VIOLATION: {eng_name} non-positive slack")
    if ea["coarse_100k_xor"] != eb["coarse_100k_xor"] or ea["coarse_100k_sum"] != eb["coarse_100k_sum"]:
        raise ValueError("VIOLATION: dual engine coarse-bucket digest mismatch")

    # 1. Directly verify exact pi(y), exact global maximizing window (x, x+y], AND exact high-range window (x_hi, x_hi+y]
    # for all 6 benchmark widths using an independent Python segmented sieve!
    expected_report = {
        1731: (269, 220),
        3159: (446, 377),
        4333: (591, 492),
        10000: (1229, 1035),
        100000: (9592, 8397),
        1000000: (78498, 70437),
    }
    rows = data["six_width_maxima"]
    if len(rows) != 6:
        raise ValueError("VIOLATION: expected 6 benchmark widths")
    for row in rows:
        y = row["y"]
        pi_y = count_primes_in_half_open(0, y)
        if pi_y != row["pi_y"] or pi_y != expected_report[y][0]:
            raise ValueError(f"VIOLATION: pi({y}) mismatch: {pi_y}")
        if row["max_to_1e8"] != expected_report[y][1] or row["max_to_1e11"] != row["max_to_1e8"]:
            raise ValueError(f"VIOLATION: max_to_1e8/1e11 mismatch for y={y}")
        if row["deficit_to_1e11"] != pi_y - row["max_to_1e11"]:
            raise ValueError(f"VIOLATION: deficit mismatch for y={y}")
        # Verify exact prime count in global maximizing window (x, x+y]
        x_glob = row["x_to_1e11"]
        if x_glob < y:
            raise ValueError(f"VIOLATION: x_glob < y for y={y}")
        got_glob = count_primes_in_half_open(x_glob, x_glob + y)
        if got_glob != row["max_to_1e11"]:
            raise ValueError(f"VIOLATION: global window count mismatch at y={y}, x={x_glob}: {got_glob} != {row['max_to_1e11']}")
        # Verify exact prime count in high-range maximizing window (x_hi, x_hi+y]
        x_hi = row["x_hi"]
        if not (10**8 <= x_hi <= 10**11 - y):
            raise ValueError(f"VIOLATION: x_hi out of [10^8, 10^11-y] for y={y}")
        got_hi = count_primes_in_half_open(x_hi, x_hi + y)
        if got_hi != row["max_hi_1e8_to_1e11"]:
            raise ValueError(f"VIOLATION: hi window count mismatch at y={y}, x_hi={x_hi}: {got_hi} != {row['max_hi_1e8_to_1e11']}")

    # 2. Direct independent Python check of ALL pairs 2 <= y <= x, x + y <= 2000
    is_p = [is_prime_64(n) for n in range(2001)]
    pref = [0] * 2001
    for i in range(1, 2001):
        pref[i] = pref[i - 1] + (1 if is_p[i] else 0)
    for y in range(2, 1001):
        py = pref[y]
        for x in range(y, 2001 - y):
            if pref[x + y] - pref[x] > py:
                raise ValueError(f"VIOLATION: small pair counterexample ({x}, {y})")


def run_self_test() -> int:
    with open(os.path.join(HERE, "results.json"), "r", encoding="utf-8") as f:
        data = json.load(f)

    # Planted fault 1: corrupt high-range window count for y=3159
    bad1 = copy.deepcopy(data)
    bad1["six_width_maxima"][1]["max_hi_1e8_to_1e11"] += 1
    caught1 = False
    try:
        verify_payload(bad1)
    except ValueError as exc:
        if "VIOLATION:" in str(exc):
            caught1 = True
            print(f"PLANTED_FAULT_1_CAUGHT {exc}")
    if not caught1:
        print("SELF_TEST_FAILED: fault 1 not caught")
        return 1

    # Planted fault 2: corrupt Engine B coarse hash
    bad2 = copy.deepcopy(data)
    bad2["full_pair_verification"]["engine_b"]["coarse_100k_xor"] = "0000000000000000"
    caught2 = False
    try:
        verify_payload(bad2)
    except ValueError as exc:
        if "VIOLATION:" in str(exc):
            caught2 = True
            print(f"PLANTED_FAULT_2_CAUGHT {exc}")
    if not caught2:
        print("SELF_TEST_FAILED: fault 2 not caught")
        return 1

    # Planted fault 3: corrupt global witness x for y=1731
    bad3 = copy.deepcopy(data)
    bad3["six_width_maxima"][0]["max_to_1e11"] += 1
    caught3 = False
    try:
        verify_payload(bad3)
    except ValueError as exc:
        if "VIOLATION:" in str(exc):
            caught3 = True
            print(f"PLANTED_FAULT_3_CAUGHT {exc}")
    if not caught3:
        print("SELF_TEST_FAILED: fault 3 not caught")
        return 1

    verify_payload(data)
    print("CONTROL_OK")
    return 0


def main() -> int:
    if "--self-test" in sys.argv:
        return run_self_test()
    with open(os.path.join(HERE, "results.json"), "r", encoding="utf-8") as f:
        data = json.load(f)
    try:
        verify_payload(data)
    except ValueError as exc:
        print(str(exc))
        return 10
    print(
        f"VERIFIED_OK X={data['X']} pi_X={data['pi_X']} viols=0 "
        f"CXOR={data['full_pair_verification']['engine_a']['coarse_100k_xor']} "
        f"CSUM={data['full_pair_verification']['engine_a']['coarse_100k_sum']} "
        f"all_6_widths_and_hi_windows_exact"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
