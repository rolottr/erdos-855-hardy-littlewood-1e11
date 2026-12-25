// Engine A for Erdos #855 (Second Hardy-Littlewood conjecture):
// Streaming Wheel-30 segmented prime sieve up to X (default 10^11), 2 forward halves with overlap.
// Computes:
//   1. Exact max_{y <= x <= X} (pi(x+y) - pi(x)) for the 6 /report/855 benchmark widths
//      (exact baseline at x <= 10^8, full [y, X-y], and high-range [10^8, X-y]).
//   2. Zero-gap elementary proof of pi(x+y) <= pi(x) + pi(y) for ALL 2 <= y <= x, x+y <= X:
//      - Exact prime-index diameter ladder covering ALL y in [2, 100,000]
//      - Exact bucket-prefix geometric ladder (B1=2000 for [10^5, 5*10^6], B2=100000 for [5*10^6, X/2])
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>
#include <vector>

using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;

static constexpr int W30_RES[8] = {1, 7, 11, 13, 17, 19, 23, 29};
static int8_t W30_IDX[30];
static constexpr u64 BUCKET_B = 2000;
static constexpr u64 COARSE_B = 100000; // = 50 * BUCKET_B
static constexpr int NW = 6;
static constexpr u64 WIDTHS[NW] = {1731, 3159, 4333, 10000, 100000, 1000000};

static inline u64 splitmix64(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct LadderStep {
    u32 k;
    u64 lo_p;
    u64 hi_bound;
    u32 stride;
    u32 k_chk;
};

struct HalfOut {
    u64 pi_count = 0;
    u64 max_all[NW] = {0}, best_x_all[NW] = {0};
    u64 max_1e8[NW] = {0}, best_x_1e8[NW] = {0};
    u64 max_hi[NW]  = {0}, best_x_hi[NW]  = {0};
    std::vector<u64> min_diam;
    u64 violations = 0;
};

int main(int argc, char** argv) {
    u64 X = (argc >= 2) ? std::strtoull(argv[1], nullptr, 10) : 101000000ULL;
    if (X < 2000000 || (X % COARSE_B) != 0) {
        std::fprintf(stderr, "X must be multiple of 100000 and >= 2000000\n");
        return 1;
    }
    auto t0 = std::chrono::steady_clock::now();

    for (int i = 0; i < 30; ++i) W30_IDX[i] = -1;
    for (int i = 0; i < 8; ++i) W30_IDX[W30_RES[i]] = (int8_t)i;

    u64 sq = std::max<u64>((u64)std::sqrt((double)X) + 100, 120000ULL);
    std::vector<u8> is_c(sq + 1, 0);
    std::vector<u32> small_primes;
    std::vector<u32> base_p30;
    u64 sq_real = (u64)std::sqrt((double)X) + 2;
    for (u64 i = 2; i <= sq; ++i) {
        if (!is_c[i]) {
            small_primes.push_back((u32)i);
            if (i >= 7 && i <= sq_real) base_p30.push_back((u32)i);
            if (i * i <= sq)
                for (u64 j = i * i; j <= sq; j += i) is_c[j] = 1;
        }
    }

    // Build zero-gap prime-index ladder covering ALL y in [2, 100002]
    // Group by stride for branchless fast loops!
    std::vector<LadderStep> lad_s1, lad_s4, lad_s8;
    for (u32 k = 1; k <= 25; ++k) {
        lad_s1.push_back({k, small_primes[k - 1], small_primes[k] - 1, 1, k});
    }
    u32 cur_k = 26;
    while (cur_k <= 9592) {
        u32 nxt_k = std::min<u32>(9593, (u32)(cur_k * 1.04) + 1);
        if (cur_k < 50) {
            lad_s1.push_back({cur_k, small_primes[cur_k - 1], small_primes[nxt_k - 1] - 1, 1, cur_k});
        } else if (cur_k < 150) {
            lad_s4.push_back({cur_k, small_primes[cur_k - 1], small_primes[nxt_k - 1] - 1, 4, cur_k - 3});
        } else {
            lad_s8.push_back({cur_k, small_primes[cur_k - 1], small_primes[nxt_k - 1] - 1, 8, cur_k - 7});
        }
        cur_k = nxt_k;
    }
    std::vector<LadderStep> ladder;
    ladder.insert(ladder.end(), lad_s1.begin(), lad_s1.end());
    size_t off_s4 = ladder.size();
    ladder.insert(ladder.end(), lad_s4.begin(), lad_s4.end());
    size_t off_s8 = ladder.size();
    ladder.insert(ladder.end(), lad_s8.begin(), lad_s8.end());

    u64 NB = X / BUCKET_B;
    std::vector<u16> b_cnt(NB, 0);

    u64 mid = (X / 2 / 300000ULL) * 300000ULL;
    u64 OVERLAP = 1500000ULL;

    auto run_worker = [&](u64 start_real, u64 end_real) -> HalfOut {
        HalfOut out;
        out.min_diam.assign(ladder.size(), ~0ULL);
        u64 sieve_lo = (start_real > OVERLAP) ? (start_real - OVERLAP) : 0;
        sieve_lo = (sieve_lo / 30) * 30;
        u64 sieve_hi = end_real;

        static constexpr u32 RING_SZ = 1u << 17;
        static constexpr u32 RING_MSK = RING_SZ - 1;
        std::vector<u64> ring(RING_SZ, 0);
        u64 p_cnt = 0;
        u64 w_left[NW] = {0, 0, 0, 0, 0, 0};

        auto check_step = [&](size_t li, u64 cur_idx, u64 p) {
            const auto& st = ladder[li];
            if (cur_idx < st.k_chk) return;
            u64 pf = ring[(cur_idx - st.k_chk) & RING_MSK];
            if (pf <= st.lo_p) return;
            u64 diam = p - pf;
            if (diam < out.min_diam[li]) {
                out.min_diam[li] = diam;
                if (diam < st.hi_bound) {
                    if (st.stride > 1) {
                        bool real_v = false;
                        for (u32 off = 0; off < st.stride; ++off) {
                            if (cur_idx >= st.k + off) {
                                u64 a = ring[(cur_idx - off - st.k) & RING_MSK];
                                u64 b = ring[(cur_idx - off) & RING_MSK];
                                if (a > st.lo_p && b - a < st.hi_bound) real_v = true;
                            }
                        }
                        if (real_v) out.violations++;
                    } else {
                        out.violations++;
                    }
                }
            }
        };

        auto push_prime = [&](u64 p) {
            ring[p_cnt & RING_MSK] = p;
            u64 cur_idx = p_cnt++;
            if (p > start_real) {
                out.pi_count++;
                b_cnt[(p - 1) / BUCKET_B]++;
            }
            for (int wi = 0; wi < NW; ++wi) {
                u64 y = WIDTHS[wi];
                if (p <= y) continue;
                u64 x_cand = (p >= 2 * y) ? (p - y) : y;
                while (w_left[wi] <= cur_idx && ring[w_left[wi] & RING_MSK] <= x_cand) w_left[wi]++;
                if (p > start_real) {
                    u64 cnt = cur_idx - w_left[wi] + 1;
                    if (x_cand <= 100000000ULL && x_cand + y <= 101000000ULL) {
                        if (cnt > out.max_1e8[wi] || (cnt == out.max_1e8[wi] && x_cand < out.best_x_1e8[wi])) {
                            out.max_1e8[wi] = cnt; out.best_x_1e8[wi] = x_cand;
                        }
                    }
                    if (x_cand <= X - y) {
                        if (cnt > out.max_all[wi] || (cnt == out.max_all[wi] && x_cand < out.best_x_all[wi])) {
                            out.max_all[wi] = cnt; out.best_x_all[wi] = x_cand;
                        }
                    }
                    if (x_cand >= 100000000ULL && x_cand <= X - y) {
                        if (cnt > out.max_hi[wi] || (cnt == out.max_hi[wi] && x_cand < out.best_x_hi[wi])) {
                            out.max_hi[wi] = cnt; out.best_x_hi[wi] = x_cand;
                        }
                    }
                }
            }
            if (p > start_real) {
                for (size_t li = 0; li < off_s4; ++li) check_step(li, cur_idx, p);
                if ((cur_idx & 3ULL) == 0) {
                    for (size_t li = off_s4; li < off_s8; ++li) check_step(li, cur_idx, p);
                }
                if ((cur_idx & 7ULL) == 0) {
                    for (size_t li = off_s8; li < ladder.size(); ++li) check_step(li, cur_idx, p);
                }
            }
        };

        if (sieve_lo == 0) { push_prime(2); push_prime(3); push_prime(5); }

        const u64 BSEG = 1ULL << 18;
        std::vector<u8> seg(BSEG);
        u64 b_start = sieve_lo / 30;
        u64 b_end = sieve_hi / 30 + 1;
        for (u64 b0 = b_start; b0 < b_end; b0 += BSEG) {
            u64 b1 = std::min(b0 + BSEG, b_end);
            u64 len_b = b1 - b0;
            std::memset(seg.data(), 0xFF, len_b);
            if (b0 == 0) seg[0] &= ~1u;
            u64 lo = b0 * 30, hi = b1 * 30 - 1;
            u8* ptr = seg.data();
            for (u32 p : base_p30) {
                if ((u64)p * p > hi) break;
                u64 qmin = std::max<u64>(p, (lo + p - 1) / p);
                u64 qbase = (qmin / 30) * 30;
                for (int j = 0; j < 8; ++j) {
                    u64 q = qbase + W30_RES[j];
                    if (q < qmin) q += 30;
                    u64 m = q * p;
                    if (m > hi) continue;
                    u8 mask = (u8)~(1u << W30_IDX[m % 30]);
                    for (u64 idx = m / 30 - b0; idx < len_b; idx += p) ptr[idx] &= mask;
                }
            }
            for (u64 i = 0; i < len_b; ++i) {
                u8 byte = ptr[i];
                if (!byte) continue;
                u64 base_v = (b0 + i) * 30;
                while (byte) {
                    int bit = __builtin_ctz(byte);
                    byte &= (u8)(byte - 1);
                    u64 p = base_v + W30_RES[bit];
                    if (p > sieve_hi) break;
                    push_prime(p);
                }
            }
        }
        return out;
    };

    HalfOut h1, h2;
    std::thread th1([&]() { h1 = run_worker(0, mid); });
    std::thread th2([&]() { h2 = run_worker(mid, X); });
    th1.join(); th2.join();

    u64 pi_X = h1.pi_count + h2.pi_count;
    u64 max_all[NW], best_x_all[NW], max_1e8[NW], best_x_1e8[NW], max_hi[NW], best_x_hi[NW];
    for (int wi = 0; wi < NW; ++wi) {
        auto pick = [](u64 m1, u64 x1, u64 m2, u64 x2, u64& mo, u64& xo) {
            if (m2 > m1 || (m2 == m1 && x2 < x1)) { mo = m2; xo = x2; }
            else { mo = m1; xo = x1; }
        };
        pick(h1.max_all[wi], h1.best_x_all[wi], h2.max_all[wi], h2.best_x_all[wi], max_all[wi], best_x_all[wi]);
        pick(h1.max_1e8[wi], h1.best_x_1e8[wi], h2.max_1e8[wi], h2.best_x_1e8[wi], max_1e8[wi], best_x_1e8[wi]);
        pick(h1.max_hi[wi],  h1.best_x_hi[wi],  h2.max_hi[wi],  h2.best_x_hi[wi],  max_hi[wi],  best_x_hi[wi]);
    }
    u64 small_viols = h1.violations + h2.violations;
    u64 tight_fail = 0;
    for (size_t li = 0; li < ladder.size(); ++li)
        if (std::min(h1.min_diam[li], h2.min_diam[li]) < ladder[li].hi_bound) tight_fail++;

    // Prefix sums + coarse B2 = 100,000 prefix sums + order-independent hash of 100k buckets
    std::vector<u64> pi_pref(NB + 1, 0);
    for (u64 b = 0; b < NB; ++b) pi_pref[b + 1] = pi_pref[b] + b_cnt[b];

    u64 NC = X / COARSE_B;
    std::vector<u64> pi_coarse(NC + 1, 0);
    u64 xh = 0, sh = 0;
    for (u64 c = 0; c < NC; ++c) {
        pi_coarse[c + 1] = pi_pref[(c + 1) * (COARSE_B / BUCKET_B)];
        u64 cnt_c = pi_coarse[c + 1] - pi_coarse[c];
        u64 h = splitmix64((c << 20) ^ cnt_c);
        xh ^= h;
        sh += h;
    }

    // Large-y zero-gap ladder:
    // Part 1: L in [100,000, min(X/2, 10,000,000)] using fine B = 2000 (only ~370 steps)
    // Part 2: L in [10,000,000, X/2] using coarse B2 = 100,000 (~750 steps, < 0.2s!)
    u64 large_steps = 0, large_fail = 0, min_slack = ~0ULL;
    auto check_bucket_ladder = [&](const std::vector<u64>& pref, u64 B, u64 L_start, u64 L_end) {
        u64 M = X / B;
        u64 L = L_start;
        while (L < L_end) {
            u64 step_b = std::max<u64>(1ULL, (u64)(L * 0.012) / B);
            u64 L_next = std::min<u64>(L_end, L + step_b * B);
            u64 a_min = L / B;
            u64 W_b = (L_next / B) + 1;
            u64 pi_L = pref[a_min];
            u64 max_win = 0;
            for (u64 a = a_min; a + W_b <= M; ++a) {
                u64 diff = pref[a + W_b] - pref[a];
                if (diff > max_win) max_win = diff;
            }
            if (M > a_min) {
                u64 a_edge = (M > W_b) ? std::max(a_min, M - W_b) : a_min;
                u64 d_edge = pref[M] - pref[a_edge];
                if (d_edge > max_win) max_win = d_edge;
            }
            if (max_win > pi_L) large_fail++;
            else if (pi_L - max_win < min_slack) min_slack = pi_L - max_win;
            large_steps++;
            L = L_next;
        }
    };
    u64 split_L = std::min<u64>(X / 2, 10000000ULL);
    check_bucket_ladder(pi_pref, BUCKET_B, 100000ULL, split_L);
    if (X / 2 > split_L) check_bucket_ladder(pi_coarse, COARSE_B, split_L, X / 2);

    auto t1 = std::chrono::steady_clock::now();
    std::printf("ENGINE=A X=%llu pi_X=%llu CXOR=%016llx CSUM=%016llx small_steps=%zu small_viols=%llu tight_fail=%llu large_steps=%llu large_fail=%llu min_slack=%llu total_s=%.3f\n",
                (unsigned long long)X, (unsigned long long)pi_X,
                (unsigned long long)xh, (unsigned long long)sh,
                ladder.size(), (unsigned long long)small_viols, (unsigned long long)tight_fail,
                (unsigned long long)large_steps, (unsigned long long)large_fail, (unsigned long long)min_slack,
                std::chrono::duration<double>(t1 - t0).count());
    for (int wi = 0; wi < NW; ++wi) {
        std::printf("W y=%llu max_1e8=%llu@%llu max_all=%llu@%llu max_hi=%llu@%llu\n",
                    (unsigned long long)WIDTHS[wi],
                    (unsigned long long)max_1e8[wi], (unsigned long long)best_x_1e8[wi],
                    (unsigned long long)max_all[wi], (unsigned long long)best_x_all[wi],
                    (unsigned long long)max_hi[wi], (unsigned long long)best_x_hi[wi]);
    }
    return 0;
}
