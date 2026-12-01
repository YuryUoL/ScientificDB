#pragma once
// BigCloudAlignmentEvaluator
// --------------------------
// Large-cloud counterpart of CloudAlignmentEvaluator (same inputs/outputs, same frame maths).
// Reuses AlignmentResult / AlignmentOptions / frame / Kabsch helpers from CloudAlignmentEvaluator.h,
// and replaces every O(n^2)+ part and the 64-point limits:
//
//   CloudAlignmentEvaluator (n <= 64)            BigCloudAlignmentEvaluator (any n)
//   ------------------------------------------   -----------------------------------------------------
//   anchors: max-area pair, O(n^2)               a1 = farthest point, a2 = max |a1 x a2|, O(n)
//   candidates: all ordered pairs, O(n^2)        norm-shell windows around a1/a2 in B, widened on demand
//   per candidate: n^2 cost matrix + bitmasks    probe 128 farthest points, then grid graph + Hopcroft-Karp
//   exact value: sort n^2 thresholds             warm-started threshold tightening (GridBottleneckEvaluator)
//
// Semantics (read this): the candidate family is "frames whose anchors correspond":
// b1 must lie within `w` of |a1| in norm and b2 within `w` of |a2| (and |a1-a2| ~ |b1-b2| within 2w).
// The window w is widened (x2) until w >= the best bottleneck found, so the result is optimal over every
// rotation whose anchor correspondence is within the final bottleneck.
//
// ---------------------------------------------------------------------------------------------
// OPTIONAL PARALLELISM (Intel oneTBB) -- OFF by default, two switches:
//   1. compile time:  -DBIGCLOUD_USE_TBB   and link TBB (-ltbb). Without it no TBB header is included.
//   2. run time:      opt.threads  (1 = off [default], 0 = all cores, N>1 = N threads)
//                     opt.set("threads", "8")
// With both on, three levels run in parallel (all share one task_arena of `threads` workers):
//   * candidates   : evaluated in fixed-size batches (opt.parallelBatch, default 16) against the
//                    incumbent at batch start; the best of the batch wins, ties -> lowest rank.
//   * shell pairs  : candidate-pair enumeration is split over b1 ranges with per-range top-K heaps.
//   * inside a solve (n >= opt.parallelMinPoints): grid build sort, edge generation, rotation of P.
// Hopcroft-Karp itself is serial. Results are deterministic for a given parallelBatch regardless of the
// thread count; they can differ slightly from the serial run (batch bound + tie-breaking).
// Memory: each concurrently running candidate owns a workspace (~100 bytes/point at 1M points
// with typical degree), so peak is about threads x that. Lower parallelBatch or threads if tight.
// ---------------------------------------------------------------------------------------------

#include <vector>
#include <string>
#include <unordered_map>
#include <cmath>
#include <algorithm>
#include <limits>
#include <cstdint>
#include <cstddef>
#include <atomic>
#include <mutex>
#include <memory>
#include <array>
#include <functional>
#include "CloudAlignmentEvaluator.h"
#include "GridBottleneckEvaluator.h"

#ifdef BIGCLOUD_USE_TBB
#include <tbb/task_arena.h>
#endif

struct BigAlignmentOptions : AlignmentOptions
{
    /// 0 = auto (start small, double until w >= best bottleneck). >0 = single fixed window, no widening.
    float anchorWindow = 0.0f;
    /// A candidate frame is only evaluated up to (frameSlack * w)^2 until an incumbent exists.
    float frameSlack = 4.0f;
    /// Max candidate anchor pairs kept per window (best-ranked). maxCandidates (base) overrides if > 0.
    size_t maxAnchorPairs = 20000;
    /// Number of farthest-from-centroid points used for the cheap probe reject.
    size_t probePoints = 128;
    /// Graph size safety cap = maxEdgesPerPoint * n + 1e6 edges (candidate is skipped if exceeded).
    size_t maxEdgesPerPoint = 40;

    // ---- parallelism (needs -DBIGCLOUD_USE_TBB; ignored otherwise) ----
    /// 1 = serial (default), 0 = all hardware threads, N>1 = N threads.
    int threads = 1;
    /// Candidates evaluated concurrently per batch (only when threads > 1).
    size_t parallelBatch = 16;
    /// Below this many points, per-solve inner parallelism is skipped (threading overhead dominates).
    size_t parallelMinPoints = 50000;

    BigAlignmentOptions() { refineIterations = 5; }
    BigAlignmentOptions(const AlignmentOptions &o) : AlignmentOptions(o) {}

    bool set(const std::string &k, const std::string &v)
    {
        if (AlignmentOptions::set(k, v))
            return true;
        try
        {
            if (k == "window")
                anchorWindow = std::stof(v);
            else if (k == "slack")
                frameSlack = std::stof(v);
            else if (k == "pairs")
                maxAnchorPairs = static_cast<size_t>(std::stoul(v));
            else if (k == "probe")
                probePoints = static_cast<size_t>(std::stoul(v));
            else if (k == "edges")
                maxEdgesPerPoint = static_cast<size_t>(std::stoul(v));
            else if (k == "threads")
                threads = std::stoi(v);
            else if (k == "batch")
                parallelBatch = static_cast<size_t>(std::stoul(v));
            else if (k == "parmin")
                parallelMinPoints = static_cast<size_t>(std::stoul(v));
            else
                return false;
            return true;
        }
        catch (...)
        {
            return false;
        }
    }
};

struct BigAlignmentResult : AlignmentResult
{
    size_t candidatesGenerated = 0;
    size_t probeRejects = 0; // killed by the cheap probe
    size_t fullSolves = 0;   // reached the grid graph + matching
    size_t edgeCapHits = 0;  // candidates skipped because the graph exceeded the cap
    float finalWindow = 0.0f;
    int threadsUsed = 1;     // 1 unless TBB is compiled in AND opt.threads requested more
};

class BigCloudAlignmentEvaluator
{
public:
    using Point3F = CloudAlignmentEvaluator::Point3F;
    using CAE = CloudAlignmentEvaluator;

    static BigAlignmentResult alignAndEvaluate(
        const std::vector<Point3F> &rawCloudA,
        const std::vector<Point3F> &rawCloudB,
        const BigAlignmentOptions &opt = BigAlignmentOptions())
    {
#ifdef BIGCLOUD_USE_TBB
        int T = opt.threads;
        if (T == 0)
            T = tbb::this_task_arena::max_concurrency();
        if (T > 1)
        {
            BigAlignmentResult r;
            tbb::task_arena arena(T);
            arena.execute([&] { r = alignImpl(rawCloudA, rawCloudB, opt, true, T); });
            return r;
        }
#endif
        return alignImpl(rawCloudA, rawCloudB, opt, false, 1);
    }

private:
    static BigAlignmentResult alignImpl(
        const std::vector<Point3F> &rawCloudA,
        const std::vector<Point3F> &rawCloudB,
        const BigAlignmentOptions &opt,
        const bool par,
        const int T)
    {
        constexpr float NOT_FOUND = GridBottleneckEvaluator::NOT_FOUND;
        BigAlignmentResult result;
        result.threadsUsed = T;
        const size_t n = rawCloudA.size();
        if (n < 2 || n != rawCloudB.size() || n > 0xFFFFFFF0u)
            return result;
        const bool bigPar = par && n >= opt.parallelMinPoints;

        // ---------- 1. Center ----------
        double ax = 0, ay = 0, az = 0, bxs = 0, bys = 0, bzs = 0;
        for (const auto &p : rawCloudA) { ax += p.x; ay += p.y; az += p.z; }
        for (const auto &p : rawCloudB) { bxs += p.x; bys += p.y; bzs += p.z; }
        const Point3F cA = {float(ax / n), float(ay / n), float(az / n)};
        const Point3F cB = {float(bxs / n), float(bys / n), float(bzs / n)};
        std::vector<Point3F> A(n), B(n);
        bigcloud_par::parFor(bigPar, n, 16384, [&](size_t b, size_t e) {
            for (size_t i = b; i < e; ++i)
            {
                A[i] = {rawCloudA[i].x - cA.x, rawCloudA[i].y - cA.y, rawCloudA[i].z - cA.z};
                B[i] = {rawCloudB[i].x - cB.x, rawCloudB[i].y - cB.y, rawCloudB[i].z - cB.z};
            }
        });

        // ---------- 2. Anchors in A, O(n) ----------
        std::vector<float> na(n), nb(n);
        size_t a1 = 0, a2 = 0;
        float maxN2 = 0.f;
        for (size_t i = 0; i < n; ++i)
        {
            const float s = A[i].x * A[i].x + A[i].y * A[i].y + A[i].z * A[i].z;
            na[i] = std::sqrt(s);
            if (s > maxN2) { maxN2 = s; a1 = i; }
            nb[i] = std::sqrt(B[i].x * B[i].x + B[i].y * B[i].y + B[i].z * B[i].z);
        }
        if (!(maxN2 > 1e-24f))
            return result;
        float bestCross = -1.f;
        for (size_t i = 0; i < n; ++i)
        {
            if (i == a1) continue;
            const float cx = A[a1].y * A[i].z - A[a1].z * A[i].y;
            const float cy = A[a1].z * A[i].x - A[a1].x * A[i].z;
            const float cz = A[a1].x * A[i].y - A[a1].y * A[i].x;
            const float c2 = cx * cx + cy * cy + cz * cz;
            if (c2 > bestCross) { bestCross = c2; a2 = i; }
        }
        float Fa[9];
        bool axisMode = false;
        if (bestCross > 1e-10f * maxN2 * maxN2 && bestCross > 0.f)
        {
            if (!CAE::makeFrame(A[a1], A[a2], Fa)) return result;
        }
        else
        {
            if (!CAE::makeAxisFrame(A[a1], Fa)) return result;
            axisMode = true;
            a2 = a1;
        }

        // ---------- 3. A in its anchor frame, bounds, order ----------
        std::vector<float> q(3 * n);
        bigcloud_par::parFor(bigPar, n, 16384, [&](size_t b, size_t e) {
            for (size_t i = b; i < e; ++i)
            {
                const auto &p = A[i];
                q[3*i+0] = Fa[0] * p.x + Fa[3] * p.y + Fa[6] * p.z;
                q[3*i+1] = Fa[1] * p.x + Fa[4] * p.y + Fa[7] * p.z;
                q[3*i+2] = Fa[2] * p.x + Fa[5] * p.y + Fa[8] * p.z;
            }
        });

        float lbGlobal = 0.f, scale = 0.f;
        {
            std::vector<float> sa(na), sb(nb);
            bigcloud_par::sortRange(bigPar, sa.begin(), sa.end(), std::less<float>());
            bigcloud_par::sortRange(bigPar, sb.begin(), sb.end(), std::less<float>());
            for (size_t i = 0; i < n; ++i)
                lbGlobal = std::max(lbGlobal, std::abs(sa[i] - sb[i]));
            scale = std::max(sa[n - 1], sb[n - 1]);
        }
        const float lbSearchSq = std::pow(std::max(0.0f, lbGlobal - 1e-5f * scale), 2.0f);
        float stopSq = std::numeric_limits<float>::max();
        if (opt.acceptDistance > 0.0f)
            stopSq = opt.acceptDistance * opt.acceptDistance;
        else if (opt.exact)
            stopSq = lbGlobal * lbGlobal;

        // farthest-first; index tie-break keeps the order identical for serial and parallel sorts
        std::vector<uint32_t> order(n);
        for (size_t i = 0; i < n; ++i) order[i] = uint32_t(i);
        bigcloud_par::sortRange(bigPar, order.begin(), order.end(), [&](uint32_t x, uint32_t y) {
            return na[x] != na[y] ? na[x] > na[y] : x < y;
        });

        // symbols -> small ints
        const bool checkSym = opt.requireSameSymbol && opt.symbolsA && opt.symbolsB &&
                              opt.symbolsA->size() == n && opt.symbolsB->size() == n;
        std::vector<uint16_t> labA, labB;
        if (checkSym)
        {
            std::unordered_map<std::string, uint16_t> ids;
            auto id = [&](const std::string &s) {
                auto it = ids.find(s);
                if (it != ids.end()) return it->second;
                const uint16_t v = uint16_t(ids.size());
                ids.emplace(s, v);
                return v;
            };
            labA.resize(n); labB.resize(n);
            for (size_t i = 0; i < n; ++i) labA[i] = id((*opt.symbolsA)[i]);
            for (size_t i = 0; i < n; ++i) labB[i] = id((*opt.symbolsB)[i]);
        }

        // B sorted by norm for shell queries
        std::vector<uint32_t> byNorm(n);
        for (size_t i = 0; i < n; ++i) byNorm[i] = uint32_t(i);
        bigcloud_par::sortRange(bigPar, byNorm.begin(), byNorm.end(), [&](uint32_t x, uint32_t y) {
            return nb[x] != nb[y] ? nb[x] < nb[y] : x < y;
        });
        std::vector<float> nbSorted(n);
        for (size_t i = 0; i < n; ++i) nbSorted[i] = nb[byNorm[i]];
        auto shell = [&](float center, float w, size_t &lo, size_t &hi) {
            lo = size_t(std::lower_bound(nbSorted.begin(), nbSorted.end(), center - w) - nbSorted.begin());
            hi = size_t(std::upper_bound(nbSorted.begin(), nbSorted.end(), center + w) - nbSorted.begin());
        };

        // target grid (built once, read-only during solves, shared by every thread)
        GridBottleneckEvaluator grid;
        {
            std::vector<float> bxyz(3 * n);
            for (size_t i = 0; i < n; ++i) { bxyz[3*i] = B[i].x; bxyz[3*i+1] = B[i].y; bxyz[3*i+2] = B[i].z; }
            grid.setTarget(bxyz.data(), n, checkSym ? labB.data() : nullptr);
            grid.setMaxEdges(opt.maxEdgesPerPoint * n + 1000000);
            grid.setParallel(par, opt.parallelMinPoints);
        }

        // ---------- 4. Candidate evaluation (thread-safe) ----------
        // One Ctx per concurrently running candidate, handed out by a pool (NOT thread_local:
        // TBB may run another outer task on a thread that is blocked in an inner parallel_for).
        struct Ctx
        {
            std::vector<float> P, Q;
            std::vector<uint16_t> QL;
            GridBottleneckEvaluator::Workspace ws;
        };
        struct Pool
        {
            std::mutex mu;
            std::vector<std::unique_ptr<Ctx>> all;
            std::vector<Ctx *> freeList;
            Ctx *get()
            {
                std::lock_guard<std::mutex> g(mu);
                if (freeList.empty()) { all.emplace_back(new Ctx()); return all.back().get(); }
                Ctx *c = freeList.back();
                freeList.pop_back();
                return c;
            }
            void put(Ctx *c) { std::lock_guard<std::mutex> g(mu); freeList.push_back(c); }
        } pool;

        const size_t m = std::min(std::max<size_t>(opt.probePoints, 1), n);
        std::atomic<size_t> sProbe{0}, sSolve{0}, sCap{0};

        // Requires grid.prepare(sqrt(boundSq)) to have been called from the controlling thread.
        auto evalCandidate = [&](Ctx &cx, const float M[9], float boundSq, std::vector<uint32_t> *matchOut) -> float {
            cx.Q.resize(3 * m);
            if (checkSym) cx.QL.resize(m);
            for (size_t k = 0; k < m; ++k)
            {
                const size_t i = order[k];
                const float x = q[3*i], y = q[3*i+1], z = q[3*i+2];
                cx.Q[3*k+0] = M[0] * x + M[1] * y + M[2] * z;
                cx.Q[3*k+1] = M[3] * x + M[4] * y + M[5] * z;
                cx.Q[3*k+2] = M[6] * x + M[7] * y + M[8] * z;
                if (checkSym) cx.QL[k] = labA[i];
            }
            if (!grid.probe(cx.Q.data(), m, boundSq, checkSym ? cx.QL.data() : nullptr))
            {
                sProbe.fetch_add(1, std::memory_order_relaxed);
                return NOT_FOUND;
            }
            cx.P.resize(3 * n);
            float *Pp = cx.P.data();
            bigcloud_par::parFor(bigPar, n, 8192, [&](size_t b, size_t e) {
                for (size_t i = b; i < e; ++i)
                {
                    const float x = q[3*i], y = q[3*i+1], z = q[3*i+2];
                    Pp[3*i+0] = M[0] * x + M[1] * y + M[2] * z;
                    Pp[3*i+1] = M[3] * x + M[4] * y + M[5] * z;
                    Pp[3*i+2] = M[6] * x + M[7] * y + M[8] * z;
                }
            });
            sSolve.fetch_add(1, std::memory_order_relaxed);
            const float v = grid.solveSqWs(cx.ws, Pp, n, boundSq, lbSearchSq, order.data(),
                                           checkSym ? labA.data() : nullptr, matchOut);
            if (cx.ws.capHit) sCap.fetch_add(1, std::memory_order_relaxed);
            return v;
        };

        auto frameFor = [&](size_t b1, size_t b2, float Fb[9]) -> bool {
            return axisMode ? CAE::makeAxisFrame(B[b1], Fb) : CAE::makeFrame(B[b1], B[b2], Fb);
        };

        // ---------- 5. Anchor windows: generate -> rank -> evaluate (batched), widen until complete ----------
        struct Cand { float cost; uint32_t b1, b2; };
        auto candLess = [](const Cand &x, const Cand &y) {
            if (x.cost != y.cost) return x.cost < y.cost;
            if (x.b1 != y.b1) return x.b1 < y.b1;
            return x.b2 < y.b2;
        };
        const size_t capPairs = opt.maxCandidates > 0 ? opt.maxCandidates : opt.maxAnchorPairs;
        const float n1 = na[a1], n2 = na[a2];
        const float d12A = CAE::pointDist(A[a1], A[a2]);

        float bestSq = NOT_FOUND;
        float M[9] = {0};
        size_t bestB1 = 0, bestB2 = 0;
        bool found = false;
        std::vector<uint32_t> bestMatch;

        // returns true when a stop criterion was reached
        auto processCandidates = [&](const std::vector<Cand> &cands, float windowBoundSq) -> bool {
            const size_t batch = par ? std::max<size_t>(1, opt.parallelBatch) : 1;
            for (size_t s = 0; s < cands.size();)
            {
                const size_t cnt = std::min(batch, cands.size() - s);
                const float bound = found ? std::nextafter(bestSq, 0.0f) : windowBoundSq;
                grid.prepare(std::sqrt(bound));   // controlling thread only, before any task starts
                std::vector<float> vals(cnt, NOT_FOUND);
                std::vector<std::vector<uint32_t>> mats(cnt);
                std::vector<std::array<float, 9>> frames(cnt);
                bigcloud_par::parFor(par && cnt > 1, cnt, 1, [&](size_t tb, size_t te) {
                    for (size_t t = tb; t < te; ++t)
                    {
                        const Cand &c = cands[s + t];
                        float Fb[9];
                        if (!frameFor(c.b1, c.b2, Fb)) continue;
                        std::copy(Fb, Fb + 9, frames[t].begin());
                        Ctx *cx = pool.get();
                        vals[t] = evalCandidate(*cx, Fb, bound, &mats[t]);
                        pool.put(cx);
                    }
                });
                int bi = -1;   // smallest value; ties -> lowest rank (deterministic)
                for (size_t t = 0; t < cnt; ++t)
                    if (vals[t] != NOT_FOUND && (bi < 0 || vals[t] < vals[bi])) bi = int(t);
                if (bi >= 0)
                {
                    bestSq = vals[bi];
                    found = true;
                    bestB1 = cands[s + bi].b1;
                    bestB2 = cands[s + bi].b2;
                    std::copy(frames[bi].begin(), frames[bi].end(), M);
                    bestMatch.swap(mats[bi]);
                    if (!opt.exact && opt.acceptDistance == 0.0f) return true;
                    if (bestSq <= stopSq) return true;
                }
                s += cnt;
            }
            return false;
        };

        float wPrev = 0.f;
        float w = opt.anchorWindow > 0.f ? opt.anchorWindow
                                         : std::max({1e-3f * scale, 2.0f * lbGlobal, opt.acceptDistance});
        if (!(w > 0.f)) w = 1e-6f;
        const float wMax = 2.0f * scale + 1e-6f;

        for (;;)
        {
            // ---- enumerate candidate anchor pairs in the window (parallel over b1 ranges) ----
            size_t lo1, hi1, lo2 = 0, hi2 = 0;
            shell(n1, w, lo1, hi1);
            if (!axisMode) shell(n2, w, lo2, hi2);

            auto offer = [&](std::vector<Cand> &h, const Cand &c) {
                if (h.size() < capPairs) { h.push_back(c); std::push_heap(h.begin(), h.end(), candLess); }
                else if (candLess(c, h.front())) { std::pop_heap(h.begin(), h.end(), candLess); h.back() = c; std::push_heap(h.begin(), h.end(), candLess); }
            };
            auto collectRange = [&](size_t pa, size_t pb, std::vector<Cand> &out) {
                if (axisMode)
                {
                    for (size_t p = pa; p < pb; ++p)
                    {
                        const uint32_t b = byNorm[p];
                        const float c1 = std::abs(n1 - nb[b]);
                        if (wPrev > 0.f && c1 <= wPrev) continue;
                        if (checkSym && labB[b] != labA[a1]) continue;
                        if (nb[b] <= 1e-6f * scale) continue;
                        offer(out, {c1, b, b});
                    }
                    return;
                }
                for (size_t p1 = pa; p1 < pb; ++p1)
                {
                    const uint32_t b1 = byNorm[p1];
                    if (checkSym && labB[b1] != labA[a1]) continue;
                    const float c1 = std::abs(n1 - nb[b1]);
                    for (size_t p2 = lo2; p2 < hi2; ++p2)
                    {
                        const uint32_t b2 = byNorm[p2];
                        if (b2 == b1) continue;
                        if (checkSym && labB[b2] != labA[a2]) continue;
                        const float c2 = std::abs(n2 - nb[b2]);
                        const float cd = std::abs(d12A - CAE::pointDist(B[b1], B[b2]));
                        if (cd > 2.0f * w) continue;
                        if (wPrev > 0.f && c1 <= wPrev && c2 <= wPrev && cd <= 2.0f * wPrev) continue; // seen
                        offer(out, {c1 + c2 + cd, b1, b2});
                    }
                }
            };

            std::vector<Cand> cands;
            {
                std::mutex mu;
                const size_t span = hi1 > lo1 ? hi1 - lo1 : 0;
                const size_t grain = std::max<size_t>(16, span / (8 * size_t(std::max(T, 1))));
                bigcloud_par::parFor(par, span, grain, [&](size_t b, size_t e) {
                    std::vector<Cand> loc;
                    collectRange(lo1 + b, lo1 + e, loc);
                    std::lock_guard<std::mutex> g(mu);
                    cands.insert(cands.end(), loc.begin(), loc.end());
                });
                std::sort(cands.begin(), cands.end(), candLess);
                if (cands.size() > capPairs) cands.resize(capPairs);
            }
            result.candidatesGenerated += cands.size();
            result.finalWindow = w;

            const float windowBoundSq = (opt.frameSlack * w) * (opt.frameSlack * w);
            if (processCandidates(cands, windowBoundSq)) break;
            if (opt.anchorWindow > 0.f) break;          // fixed window: single pass
            if (found && bestSq <= w * w) break;        // every frame that could beat the incumbent was in the window
            if (w >= wMax) break;
            // Pairs seen in earlier windows may only be skipped once an incumbent exists: before that they
            // were evaluated under the finite window bound (sigma*w)^2 and may have been rejected merely
            // because that bound was too small. Without an incumbent, re-enumerate and re-evaluate them.
            wPrev = found ? w : 0.0f;
            w *= 2.0f;
        }

        result.probeRejects = sProbe.load();
        result.fullSolves = sSolve.load();
        result.edgeCapHits = sCap.load();
        if (!found)
            return result;

        // ---------- 6. Refinement: Kabsch on the current matching, keep only strict improvements ----------
        std::vector<size_t> matching(bestMatch.begin(), bestMatch.end());
        int iters = 0;
        if (opt.refineIterations > 0 && bestSq > stopSq)
        {
            Ctx refCtx;
            std::vector<uint32_t> tmp;
            for (int it = 0; it < opt.refineIterations; ++it)
            {
                float Rk[9], Mn[9];
                if (!CAE::kabsch(A, B, matching, Rk)) break;
                CAE::matMul3(Rk, Fa, Mn);
                const float bound = std::nextafter(bestSq, 0.0f);
                grid.prepare(std::sqrt(bound));
                const float v = evalCandidate(refCtx, Mn, bound, &tmp);
                if (v == NOT_FOUND) break;
                for (int k = 0; k < 9; ++k) M[k] = Mn[k];
                bestSq = v;
                matching.assign(tmp.begin(), tmp.end());
                ++iters;
                if (bestSq <= stopSq) break;
            }
            result.probeRejects = sProbe.load();
            result.fullSolves = sSolve.load();
            result.edgeCapHits = sCap.load();
        }

        // ---------- 7. Result ----------
        float R[9];
        CAE::rotationFromFrames(Fa, M, R);
        result.success = true;
        result.bestBottleneck = std::sqrt(bestSq);
        result.bestB1 = bestB1;
        result.bestB2 = bestB2;
        result.matching = std::move(matching);
        result.refineIterationsUsed = iters;
        for (int k = 0; k < 9; ++k) result.rotation[k] = R[k];
        result.translation[0] = cB.x - (R[0] * cA.x + R[1] * cA.y + R[2] * cA.z);
        result.translation[1] = cB.y - (R[3] * cA.x + R[4] * cA.y + R[5] * cA.z);
        result.translation[2] = cB.z - (R[6] * cA.x + R[7] * cA.y + R[8] * cA.z);
        result.bestRotatedPointsA.resize(3 * n);
        bigcloud_par::parFor(bigPar, n, 16384, [&](size_t b, size_t e) {
            for (size_t i = b; i < e; ++i)
            {
                const float x = q[3*i], y = q[3*i+1], z = q[3*i+2];
                result.bestRotatedPointsA[3*i+0] = M[0] * x + M[1] * y + M[2] * z + cB.x;
                result.bestRotatedPointsA[3*i+1] = M[3] * x + M[4] * y + M[5] * z + cB.y;
                result.bestRotatedPointsA[3*i+2] = M[6] * x + M[7] * y + M[8] * z + cB.z;
            }
        });
        return result;
    }
};