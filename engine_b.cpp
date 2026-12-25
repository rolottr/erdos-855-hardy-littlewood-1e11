// Engine B for Erdos #855: COMPLETELY INDEPENDENT Wheel-6 streaming prime sieve,
// 4 reverse dynamically-scheduled chunks, independent stride-5/stride-7 small ladder,
// and independent B1=2500 / B2=100000 bucket-prefix verification!
#include <algorithm>
#include <atomic>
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

static constexpr u64 BUCKET_B = 2500;
static constexpr u64 COARSE_B = 100000; // = 40 * BUCKET_B
static constexpr int NW = 6;
static constexpr u64 WIDTHS[NW] = {1731, 3159, 4333, 10000, 100000, 1000000};

static inline u64 splitmix64(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct LadderStep { u32 k; u64 lo_p; u64 hi_bound; u32 stride; u32 k_chk; };

struct ChunkOut {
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

    u64 sq = std::max<u64>((u64)std::sqrt((double)X) + 100, 120000ULL);
    std::vector<u8> is_c(sq + 1, 0);
    std::vector<u32> small_primes, base_p6;
    u64 sq_real = (u64)std::sqrt((double)X) + 2;
    for (u64 i = 2; i <= sq; ++i) {
        if (!is_c[i]) {
            small_primes.push_back((u32)i);
            if (i >= 5 && i <= sq_real) base_p6.push_back((u32)i);
            if (i * i <= sq)
                for (u64 j = i * i; j <= sq; j += i) is_c[j] = 1;
        }
    }

    // Independent ladder parameters (1.035x step, stride 5 and stride 7)
    std::vector<LadderStep> lad_s1, lad_s5, lad_s7;
    for (u32 k = 1; k <= 28; ++k) {
        lad_s1.push_back({k, small_primes[k - 1], small_primes[k] - 1, 1, k});
    }
    u32 cur_k = 29;
    while (cur_k <= 9592) {
        u32 nxt_k = std::min<u32>(9593, (u32)(cur_k * 1.035) + 1);
        if (cur_k < 55) {
            lad_s1.push_back({cur_k, small_primes[cur_k - 1], small_primes[nxt_k - 1] - 1, 1, cur_k});
        } else if (cur_k < 180) {
            lad_s5.push_back({cur_k, small_primes[cur_k - 1], small_primes[nxt_k - 1] - 1, 5, cur_k - 4});
        } else {
            lad_s7.push_back({cur_k, small_primes[cur_k - 1], small_primes[nxt_k - 1] - 1, 7, cur_k - 6});
        }
        cur_k = nxt_k;
    }
    std::vector<LadderStep> ladder;
    ladder.insert(ladder.end(), lad_s1.begin(), lad_s1.end());
    size_t off_s5 = ladder.size();
    ladder.insert(ladder.end(), lad_s5.begin(), lad_s5.end());
    size_t off_s7 = ladder.size();
    ladder.insert(ladder.end(), lad_s7.begin(), lad_s7.end());

    u64 NB = X / BUCKET_B;
    std::vector<u16> b_cnt(NB, 0);

    // 4 chunks aligned to 300,000 (multiple of 6 and 2500 and 100000!)
    u64 cbounds[5];
    cbounds[0] = 0;
    for (int c = 1; c < 4; ++c) cbounds[c] = (X * c / 4 / 300000ULL) * 300000ULL;
    cbounds[4] = X;
    ChunkOut couts[4];
    std::atomic<int> next_c{3};
    u64 OVERLAP = 1500000ULL;

    auto worker = [&]() {
        static constexpr u32 RING_SZ = 1u << 17;
        static constexpr u32 RING_MSK = RING_SZ - 1;
        std::vector<u64> ring(RING_SZ, 0);
        // Wheel-6 segment: WSEG words = 256 KB = 6,291,456 integers
        static constexpr u64 WSEG = 1ULL << 15;
        std::vector<u64> seg(WSEG);

        while (true) {
            int cid = next_c.fetch_sub(1);
            if (cid < 0) break;
            u64 start_real = cbounds[cid];
            u64 end_real = cbounds[cid + 1];
            ChunkOut& out = couts[cid];
            out.min_diam.assign(ladder.size(), ~0ULL);

            u64 sieve_lo = (start_real > OVERLAP) ? (start_real - OVERLAP) : 0;
            // Align sieve_lo down to multiple of 192 (1 word of Wheel-6 = 32*6 = 192 ints)
            sieve_lo = (sieve_lo / 192ULL) * 192ULL;
            u64 sieve_hi = end_real;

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
                    for (size_t li = 0; li < off_s5; ++li) check_step(li, cur_idx, p);
                    if ((cur_idx % 5ULL) == 0) {
                        for (size_t li = off_s5; li < off_s7; ++li) check_step(li, cur_idx, p);
                    }
                    if ((cur_idx % 7ULL) == 0) {
                        for (size_t li = off_s7; li < ladder.size(); ++li) check_step(li, cur_idx, p);
                    }
                }
            };

            if (sieve_lo == 0) { push_prime(2); push_prime(3); }

            u64 w_start = sieve_lo / 192ULL;
            u64 w_end = sieve_hi / 192ULL + 1;
            for (u64 w0 = w_start; w0 < w_end; w0 += WSEG) {
                u64 w1 = std::min(w0 + WSEG, w_end);
                u64 len_w = w1 - w0;
                std::memset(seg.data(), 0xFF, len_w * sizeof(u64));
                if (w0 == 0) seg[0] &= ~1ULL; // 1 is not prime
                u64 lo = w0 * 192ULL;
                u64 hi = w1 * 192ULL - 1;
                u64* ptr = seg.data();
                u64 bit_base = w0 * 64ULL;
                u64 blen = len_w * 64ULL;
                for (u32 p : base_p6) {
                    if ((u64)p * p > hi) break;
                    u64 qmin = std::max<u64>(p, (lo + p - 1) / p);
                    u64 qbase = (qmin / 6) * 6;
                    for (int r : {1, 5}) {
                        u64 q = qbase + r;
                        if (q < qmin) q += 6;
                        u64 m = q * p;
                        if (m > hi) continue;
                        u64 gb = (m / 6) * 2 + ((m % 6 == 5) ? 1ULL : 0ULL);
                        u64 lb = gb - bit_base;
                        u64 step = (u64)p * 2;
                        for (; lb < blen; lb += step) ptr[lb >> 6] &= ~(1ULL << (lb & 63));
                    }
                }
                for (u64 wi = 0; wi < len_w; ++wi) {
                    u64 word = ptr[wi];
                    if (!word) continue;
                    u64 base_q = (w0 + wi) * 32ULL;
                    while (word) {
                        int bit = __builtin_ctzll(word);
                        word &= word - 1;
                        u64 p = (base_q + (u64)(bit >> 1)) * 6ULL + ((bit & 1) ? 5ULL : 1ULL);
                        if (p > sieve_hi) break;
                        push_prime(p);
                    }
                }
            }
        }
    };

    std::thread ta(worker), tb(worker);
    ta.join(); tb.join();

    u64 pi_X = 0, small_viols = 0;
    u64 max_all[NW] = {0}, best_x_all[NW] = {0}, max_1e8[NW] = {0}, best_x_1e8[NW] = {0}, max_hi[NW] = {0}, best_x_hi[NW] = {0};
    std::vector<u64> min_d(ladder.size(), ~0ULL);
    for (int c = 0; c < 4; ++c) {
        pi_X += couts[c].pi_count;
        small_viols += couts[c].violations;
        for (size_t li = 0; li < ladder.size(); ++li)
            if (couts[c].min_diam[li] < min_d[li]) min_d[li] = couts[c].min_diam[li];
        auto upd = [](u64 m, u64 x, u64& mo, u64& xo) {
            if (m > mo || (m == mo && x < xo)) { mo = m; xo = x; }
        };
        for (int wi = 0; wi < NW; ++wi) {
            upd(couts[c].max_all[wi], couts[c].best_x_all[wi], max_all[wi], best_x_all[wi]);
            upd(couts[c].max_1e8[wi], couts[c].best_x_1e8[wi], max_1e8[wi], best_x_1e8[wi]);
            upd(couts[c].max_hi[wi],  couts[c].best_x_hi[wi],  max_hi[wi],  best_x_hi[wi]);
        }
    }
    u64 tight_fail = 0;
    for (size_t li = 0; li < ladder.size(); ++li)
        if (min_d[li] < ladder[li].hi_bound) tight_fail++;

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

    u64 large_steps = 0, large_fail = 0, min_slack = ~0ULL;
    auto check_bucket_ladder = [&](const std::vector<u64>& pref, u64 B, u64 L_start, u64 L_end) {
        u64 M = X / B;
        u64 L = L_start;
        while (L < L_end) {
            u64 step_b = std::max<u64>(1ULL, (u64)(L * 0.011) / B);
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
    std::printf("ENGINE=B X=%llu pi_X=%llu CXOR=%016llx CSUM=%016llx small_steps=%zu small_viols=%llu tight_fail=%llu large_steps=%llu large_fail=%llu min_slack=%llu total_s=%.3f\n",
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
