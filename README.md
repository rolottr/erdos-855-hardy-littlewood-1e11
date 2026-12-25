# Erdős Problem #855 — Dual-Verified Second Hardy–Littlewood Check to $x + y \le 10^{11}$

**Partial finite computational result.** Erdős Problem #855 (the Second Hardy–Littlewood conjecture) asks whether
$$\pi(x + y) \le \pi(x) + \pi(y)$$
for all sufficiently large integers $x, y$.

This repository delivers two completely dual-verified finite computational extensions up to **$X = 10^{11}$** (`pi(10^{11}) = 4,118,054,813`):
1. **Zero-gap elementary verification of $\pi(x+y) \le \pi(x) + \pi(y)$ for EVERY integer pair $2 \le y \le x$ with $x + y \le 10^{11}$** — **2.5× beyond Axler (2019, `arXiv:1909.12625`, Prop. 2.4: $x + y \le 39,708,229,123$)**, with zero dependence on external analytic theorems.
2. **Exact maxima of $\pi(x+y) - \pi(x)$ for all 6 benchmark widths** from the July 2026 working report (`erdosproblemaday.com/report/855`, $x \le 10^8$), extended **1,000×** to $y \le x \le 10^{11} - y$ together with exact high-range maxima on $[10^8, 10^{11} - y]$.

Erdős Problem #855 remains open; no asymptotic claim is made.

## 1. Exact 6-Width Window Maxima through $10^{11}$ (1,000× Extension of `/report/855`)

| Width $y$ | $\pi(y)$ | Global max on $[y, 10^{11}-y]$ | Deficit $\pi(y)-\max$ | Least global max $x$ | High-range max on $[10^8, 10^{11}-y]$ | Least high-range $x$ |
|---:|---:|---:|---:|---:|---:|---:|
| `1,731` | `269` | **`220`** | `49` | `1,970` | **`128`** | `462,386,588` |
| `3,159` | `446` | **`377`** | `69` | `3,202` | **`213`** | `114,626,878` |
| `4,333` | `591` | **`492`** | `99` | `4,420` | **`286`** | `114,626,874` |
| `10,000` | `1,229` | **`1,035`** | `194` | `10,029` | **`611`** | `114,621,207` |
| `100,000` | `9,592` | **`8,397`** | `1,195` | `100,041` | **`5,540`** | `102,240,811` |
| `1,000,000` | `78,498` | **`70,437`** | `8,061` | `1,000,113` | **`54,453`** | `101,848,017` |

*(At $x \le 10^8$, all 6 maxima match `erdosproblemaday.com/report/855` identically; note ties in $x$ where endpoints are composite, e.g., $x=1970..1972$ all give `220` primes in $(x, x+1731]$.)*

## 2. Elementary Zero-Gap Proof for All Pairs $2 \le y \le x,\; x + y \le 10^{11}$

Any counterexample pair $(x, y)$ with $2 \le y \le x$ and $x + y \le 10^{11}$ satisfies $2 \le y \le 5 \cdot 10^{10}$. Both engines prove zero counterexamples exist across the entire range via two overlapping elementary coverings:
- **Small $y \in [2, 100{,}002]$ (prime-index diameter ladder):** For a sequence $1 = k_0 < k_1 < \dots < k_m = 9593$ ($p_{9593} - 1 = 100{,}002$), any $y \in [p_{k_j}, p_{k_{j+1}}-1]$ satisfies $\pi(y) \ge k_j$, so $\pi(x+y) - \pi(x) \ge \pi(y)+1$ would force $k_j+1$ consecutive primes $p_n > p_{k_j}$ with $p_{n+k_j} - p_n \le y - 1 < p_{k_{j+1}} - 1$. Both engines verify `0` violations across all `4,118,054,813` primes up to $10^{11}$ (with `0` tight stride failures).
- **Large $y \in [100{,}000, 5 \cdot 10^{10}]$ (bucket-prefix geometric ladder):** Partitioning $[0, 10^{11}]$ into exact prime-count buckets of width $B_1$ (`2000` in Engine A, `2500` in Engine B) for $y \in [10^5, 10^7]$ and $B_2 = 10^5$ for $y \in [10^7, 5\cdot 10^{10}]$, any $y \in [L_j, L_{j+1}]$ and $x \ge y$ satisfy $\pi(x+y)-\pi(x) \le \pi((a + L_{j+1}/B + 1)B) - \pi(aB)$ with $a = \lfloor x/B \rfloor \ge L_j/B$. Every geometric interval satisfies $\max_a (\dots) \le \pi(L_j)$ with **`0` failures** and minimum slack **`880` primes** (Engine A) / **`803` primes** (Engine B).

## Dual Independent Verification

Two independently written C++20 streaming engines ran to $X = 10^{11}$ and agreed identically on `pi(10^11) = 4,118,054,813`, all 6 global and high-range maxima, `0` pair violations, and order-independent `splitmix64` digests over all $1,000,000$ prime-count buckets of width $10^5$:
- `engine_a.cpp`: Wheel-30 sieve, 2 forward halves, 165-step small ladder (stride 1/4/8), 1,185-step $B_1=2000/B_2=10^5$ ladder (`357.72s`).
- `engine_b.cpp`: Wheel-6 sieve, 4 reverse chunks, 185-step small ladder (stride 1/5/7), 1,279-step $B_1=2500/B_2=10^5$ ladder (`338.68s`).
- Shared digests: `CXOR = 77701138c756c6b0`, `CSUM = fdbc8d37d44e7364`.

## Reproduce & Verify

Fast deterministic verification (Python 3.9+ stdlib only, `< 2s` — directly verifies all 6 global and high-range prime-count windows and $\pi(y)$ by independent segmented sieve, plus small-pair exhaust & planted faults):
```sh
python3 verify.py
python3 verify.py --self-test
```

Full C++20 dual-engine recomputation to $10^{11}$ (`~11.5 min` total on 2 cores, `< 500 MB` RAM):
```sh
g++ -O3 -march=native -pthread -std=c++20 engine_a.cpp -o engine_a && ./engine_a 100000000000
g++ -O3 -march=native -pthread -std=c++20 engine_b.cpp -o engine_b && ./engine_b 100000000000
```

## Acknowledgments
Builds on and validates against the July 2026 working report (`erdosproblemaday.com/report/855`) and C. Axler (*Some Results on a Conjecture of Hardy and Littlewood*, `arXiv:1909.12625`, 2019).
