#include "ScientificExperiments.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <future>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <tuple>

#if defined(__unix__) || defined(__APPLE__)
#include <sys/resource.h>
#endif

namespace fs = std::filesystem;

namespace
{
std::string nowIsoUtc()
{
    auto now = std::chrono::system_clock::now();
    std::time_t tt = std::chrono::system_clock::to_time_t(now);
    std::tm tmUtc{};
#if defined(_WIN32)
    gmtime_s(&tmUtc, &tt);
#else
    gmtime_r(&tt, &tmUtc);
#endif
    std::ostringstream oss;
    oss << std::put_time(&tmUtc, "%Y-%m-%dT%H:%M:%SZ");
    return oss.str();
}

std::string csvEscape(const std::string &s)
{
    if (s.find_first_of(",\"\n\r") == std::string::npos)
        return s;
    std::string out = "\"";
    for (char c : s)
    {
        if (c == '"')
            out += "\"\"";
        else
            out += c;
    }
    out += "\"";
    return out;
}

void buildRotationFromEuler(float rx, float ry, float rz, float R[9])
{
    const float cx = std::cos(rx), sx = std::sin(rx);
    const float cy = std::cos(ry), sy = std::sin(ry);
    const float cz = std::cos(rz), sz = std::sin(rz);

    float Rx[9] = {
        1.0f, 0.0f, 0.0f,
        0.0f, cx,  -sx,
        0.0f, sx,   cx
    };
    float Ry[9] = {
        cy,   0.0f, sy,
        0.0f, 1.0f, 0.0f,
       -sy,   0.0f, cy
    };
    float Rz[9] = {
        cz,  -sz,  0.0f,
        sz,   cz,  0.0f,
        0.0f, 0.0f, 1.0f
    };

    auto mul3 = [](const float A[9], const float B[9], float C[9]) {
        for (int r = 0; r < 3; ++r)
        {
            for (int c = 0; c < 3; ++c)
            {
                C[r * 3 + c] = A[r * 3 + 0] * B[0 * 3 + c] +
                               A[r * 3 + 1] * B[1 * 3 + c] +
                               A[r * 3 + 2] * B[2 * 3 + c];
            }
        }
    };

    float RyRx[9];
    mul3(Ry, Rx, RyRx);
    mul3(Rz, RyRx, R);
}

void applyRigid3(const float R[9], const float t[3],
                 float x, float y, float z,
                 float &ox, float &oy, float &oz)
{
    ox = R[0] * x + R[1] * y + R[2] * z + t[0];
    oy = R[3] * x + R[4] * y + R[5] * z + t[1];
    oz = R[6] * x + R[7] * y + R[8] * z + t[2];
}

double frobeniusDiff3x3(const float A[9], const float B[9])
{
    double sumSq = 0.0;
    for (int i = 0; i < 9; ++i)
    {
        double d = static_cast<double>(A[i]) - static_cast<double>(B[i]);
        sumSq += d * d;
    }
    return std::sqrt(sumSq);
}

double vec3DiffNorm(const float a[3], const float b[3])
{
    double dx = static_cast<double>(a[0]) - static_cast<double>(b[0]);
    double dy = static_cast<double>(a[1]) - static_cast<double>(b[1]);
    double dz = static_cast<double>(a[2]) - static_cast<double>(b[2]);
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

void computeCloudGeometryMetrics(const std::vector<CloudAlignmentEvaluator::Point3F> &pts,
                                 double &diameter,
                                 double &deltaArea,
                                 double &aspectRho)
{
    diameter = 0.0;
    deltaArea = 0.0;
    aspectRho = 0.0;
    const size_t n = pts.size();
    if (n < 2)
        return;

    double cx = 0.0, cy = 0.0, cz = 0.0;
    float minX = pts[0].x, maxX = pts[0].x;
    float minY = pts[0].y, maxY = pts[0].y;
    float minZ = pts[0].z, maxZ = pts[0].z;
    for (const auto &p : pts)
    {
        cx += p.x; cy += p.y; cz += p.z;
        minX = std::min(minX, p.x); maxX = std::max(maxX, p.x);
        minY = std::min(minY, p.y); maxY = std::max(maxY, p.y);
        minZ = std::min(minZ, p.z); maxZ = std::max(maxZ, p.z);
    }
    cx /= static_cast<double>(n);
    cy /= static_cast<double>(n);
    cz /= static_cast<double>(n);

    double maxDist = 0.0;
    if (n <= 500)
    {
        for (size_t i = 0; i < n; ++i)
        {
            for (size_t j = i + 1; j < n; ++j)
            {
                double dx = pts[i].x - pts[j].x;
                double dy = pts[i].y - pts[j].y;
                double dz = pts[i].z - pts[j].z;
                double d = std::sqrt(dx * dx + dy * dy + dz * dz);
                if (d > maxDist)
                    maxDist = d;
            }
        }
    }
    else
    {
        auto distSq = [&](size_t i, size_t j) {
            double dx = pts[i].x - pts[j].x;
            double dy = pts[i].y - pts[j].y;
            double dz = pts[i].z - pts[j].z;
            return dx * dx + dy * dy + dz * dz;
        };
        size_t p0 = 0;
        double best = -1.0;
        for (size_t i = 0; i < n; ++i)
        {
            double dx = pts[i].x - cx, dy = pts[i].y - cy, dz = pts[i].z - cz;
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 > best) { best = d2; p0 = i; }
        }
        size_t p1 = p0;
        best = -1.0;
        for (size_t i = 0; i < n; ++i)
        {
            double d2 = distSq(p0, i);
            if (d2 > best) { best = d2; p1 = i; }
        }
        best = -1.0;
        for (size_t i = 0; i < n; ++i)
        {
            double d2 = distSq(p1, i);
            if (d2 > best) { best = d2; }
        }
        maxDist = std::sqrt(std::max(0.0, best));
    }
    diameter = std::max(maxDist, 1e-12);

    const size_t stride = (n > 60) ? std::max<size_t>(1, n / 30) : 1;
    double maxArea = 0.0;
    for (size_t i = 0; i < n; i += stride)
    {
        for (size_t j = i + stride; j < n; j += stride)
        {
            double ux = pts[j].x - pts[i].x;
            double uy = pts[j].y - pts[i].y;
            double uz = pts[j].z - pts[i].z;
            for (size_t k = j + stride; k < n; k += stride)
            {
                double vx = pts[k].x - pts[i].x;
                double vy = pts[k].y - pts[i].y;
                double vz = pts[k].z - pts[i].z;
                double crx = uy * vz - uz * vy;
                double cry = uz * vx - ux * vz;
                double crz = ux * vy - uy * vx;
                double area = 0.5 * std::sqrt(crx * crx + cry * cry + crz * crz);
                if (area > maxArea)
                    maxArea = area;
            }
        }
    }
    deltaArea = maxArea;

    double sumR2 = 0.0;
    for (const auto &p : pts)
    {
        double dx = p.x - cx, dy = p.y - cy, dz = p.z - cz;
        sumR2 += dx * dx + dy * dy + dz * dz;
    }
    double rmsR = std::sqrt(sumR2 / static_cast<double>(n));
    double dxBox = std::max<double>(maxX - minX, 1e-15);
    double dyBox = std::max<double>(maxY - minY, 1e-15);
    double dzBox = std::max<double>(maxZ - minZ, 1e-15);
    double minDim = std::min({dxBox, dyBox, dzBox});
    double maxDim = std::max({dxBox, dyBox, dzBox});
    aspectRho = (maxDim > 0.0) ? (minDim / maxDim) : 0.0;
    if (aspectRho == 0.0 && diameter > 0.0)
        aspectRho = rmsR / diameter;
}
} // namespace

ScientificExperiments::ScientificExperiments(MolecularDatasetStore &store)
    : m_store(store)
{
}

long ScientificExperiments::readPeakRssKb()
{
#if defined(__unix__) || defined(__APPLE__)
    struct rusage ru{};
    if (getrusage(RUSAGE_SELF, &ru) == 0)
    {
#if defined(__APPLE__)
        return static_cast<long>(ru.ru_maxrss / 1024L);
#else
        return static_cast<long>(ru.ru_maxrss);
#endif
    }
#endif
    return -1L;
}

void ScientificExperiments::computeRuntimeStats(const std::vector<double> &samplesMs,
                                                double &minMs, double &medMs, double &meanMs,
                                                double &stdMs, double &p90Ms)
{
    if (samplesMs.empty())
    {
        minMs = medMs = meanMs = stdMs = p90Ms = 0.0;
        return;
    }

    std::vector<double> sorted = samplesMs;
    std::sort(sorted.begin(), sorted.end());

    minMs = sorted.front();
    const size_t k = sorted.size();
    if (k % 2 == 1)
        medMs = sorted[k / 2];
    else
        medMs = 0.5 * (sorted[k / 2 - 1] + sorted[k / 2]);

    double sum = std::accumulate(sorted.begin(), sorted.end(), 0.0);
    meanMs = sum / static_cast<double>(k);

    double sqSum = 0.0;
    for (double v : sorted)
    {
        double d = v - meanMs;
        sqSum += d * d;
    }
    stdMs = (k > 1) ? std::sqrt(sqSum / static_cast<double>(k - 1)) : 0.0;

    const size_t idx90 = std::min(k - 1, static_cast<size_t>(std::ceil(0.90 * static_cast<double>(k))) - 1);
    p90Ms = sorted[idx90];
}

size_t ScientificExperiments::computeLargeReps(size_t n, size_t maxReps, size_t minReps)
{
    if (minReps >= maxReps)
        return maxReps;

    maxReps = std::max<size_t>(1, maxReps);
    minReps = std::max<size_t>(1, std::min(minReps, maxReps));
    if (n <= 250)
        return maxReps;
    if (n >= 500000)
        return minReps;

    const double tMin = std::log10(250.0);
    const double tMax = std::log10(500000.0);
    const double tCur = std::clamp((std::log10(static_cast<double>(n)) - tMin) / (tMax - tMin), 0.0, 1.0);
    double reps = static_cast<double>(maxReps) * std::pow(static_cast<double>(minReps) / static_cast<double>(maxReps), tCur);
    return std::max<size_t>(minReps, static_cast<size_t>(std::llround(reps)));
}

ScientificExperiments::GeneratedPair ScientificExperiments::generateSyntheticPair(
    size_t n,
    const std::string &distribution,
    double absNoise,
    double coordScale,
    uint64_t seed,
    SyntheticMoleculeGenerator::NoiseMetric metric,
    bool requireSameSymbol)
{
    GeneratedPair out;
    n = std::max<size_t>(2, n);
    out.cloudA.resize(n);
    out.cloudB.resize(n);
    out.symbolsA.resize(n);
    out.symbolsB.resize(n);
    out.gtPermAtoB.resize(n);

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::uniform_real_distribution<float> boxDist(-3.0f, 3.0f);
    std::normal_distribution<float> norm01(0.0f, 1.0f);
    std::uniform_real_distribution<float> angleDist(-3.14159265f, 3.14159265f);
    std::uniform_real_distribution<float> transDist(-5.0f, 5.0f);

    const std::vector<std::string> palette = {"C", "N", "O", "F", "H"};
    std::uniform_int_distribution<size_t> symDist(0, palette.size() - 1);
    for (size_t i = 0; i < n; ++i)
    {
        out.symbolsA[i] = requireSameSymbol ? palette[symDist(rng)] : "C";
    }

    if (distribution == "uniform_sphere")
    {
        for (size_t i = 0; i < n; ++i)
        {
            float gx = norm01(rng), gy = norm01(rng), gz = norm01(rng);
            float len = std::sqrt(gx * gx + gy * gy + gz * gz);
            if (len < 1e-12f) { gx = 1.0f; gy = 0.0f; gz = 0.0f; len = 1.0f; }
            float r = 3.0f * std::cbrt(static_cast<float>(u01(rng)));
            out.cloudA[i] = {r * gx / len, r * gy / len, r * gz / len};
        }
    }
    else if (distribution == "gaussian")
    {
        for (size_t i = 0; i < n; ++i)
            out.cloudA[i] = {1.5f * norm01(rng), 1.5f * norm01(rng), 1.5f * norm01(rng)};
    }
    else if (distribution == "multi_cluster")
    {
        const int numClusters = 5;
        std::vector<std::array<float, 3>> centers(numClusters);
        for (int c = 0; c < numClusters; ++c)
            centers[c] = {boxDist(rng) * 1.5f, boxDist(rng) * 1.5f, boxDist(rng) * 1.5f};
        for (size_t i = 0; i < n; ++i)
        {
            const auto &ctr = centers[i % numClusters];
            out.cloudA[i] = {
                ctr[0] + 0.25f * norm01(rng),
                ctr[1] + 0.25f * norm01(rng),
                ctr[2] + 0.25f * norm01(rng)
            };
        }
    }
    else if (distribution == "nearly_planar")
    {
        const float zJitter = 1e-4f;
        for (size_t i = 0; i < n; ++i)
            out.cloudA[i] = {boxDist(rng), boxDist(rng), zJitter * norm01(rng)};
    }
    else if (distribution == "nearly_collinear")
    {
        const float perpJitter = 1e-4f;
        for (size_t i = 0; i < n; ++i)
            out.cloudA[i] = {boxDist(rng) * 2.0f, perpJitter * norm01(rng), perpJitter * norm01(rng)};
    }
    else if (distribution == "general")
    {
        for (size_t i = 0; i < n; ++i)
        {
            float t = static_cast<float>(i) / static_cast<float>(std::max<size_t>(1, n - 1));
            out.cloudA[i] = {
                2.5f * std::cos(6.0f * t) + 0.6f * norm01(rng),
                2.5f * std::sin(6.0f * t) + 0.6f * norm01(rng),
                4.0f * (t - 0.5f) + 0.6f * norm01(rng)
            };
        }
    }
    else
    {
        for (size_t i = 0; i < n; ++i)
            out.cloudA[i] = {boxDist(rng), boxDist(rng), boxDist(rng)};
    }

    const float fScale = static_cast<float>(coordScale);
    for (auto &p : out.cloudA)
    {
        p.x *= fScale;
        p.y *= fScale;
        p.z *= fScale;
    }

    computeCloudGeometryMetrics(out.cloudA, out.diameterA, out.deltaArea, out.aspectRho);
    
    const float noiseSigma = static_cast<float>(absNoise);
    out.noiseSigma = static_cast<double>(noiseSigma);

    buildRotationFromEuler(angleDist(rng), angleDist(rng), angleDist(rng), out.gtRotation);
    out.gtTranslation[0] = transDist(rng) * fScale;
    out.gtTranslation[1] = transDist(rng) * fScale;
    out.gtTranslation[2] = transDist(rng) * fScale;

    std::vector<size_t> perm(n);
    std::iota(perm.begin(), perm.end(), size_t(0));
    std::shuffle(perm.begin(), perm.end(), rng);
    out.gtPermAtoB = perm;

    std::mt19937 noiseGen(static_cast<unsigned>(rng()));
    std::uniform_real_distribution<float> uNoise01(0.0f, 1.0f);
    std::normal_distribution<float> nNoise01(0.0f, 1.0f);

    for (size_t i = 0; i < n; ++i)
    {
        float rx, ry, rz;
        applyRigid3(out.gtRotation, out.gtTranslation,
                    out.cloudA[i].x, out.cloudA[i].y, out.cloudA[i].z,
                    rx, ry, rz);
        if (noiseSigma > 0.0f)
        {
            SyntheticMoleculeGenerator::applyNoise3D(
                rx, ry, rz, noiseSigma, metric, noiseGen, uNoise01, nNoise01);
        }
        const size_t dstIdx = perm[i];
        out.cloudB[dstIdx] = {rx, ry, rz};
        out.symbolsB[dstIdx] = out.symbolsA[i];
    }

    return out;
}

TrialRecord ScientificExperiments::evalPairDist(
    const std::string &expId,
    const std::string &category,
    uint64_t seed,
    size_t n,
    size_t trialIdx,
    const GeneratedPair &pair,
    const ExperimentConfig &cfg)
{
    TrialRecord rec;
    rec.experimentId = expId;
    rec.category = category;
    rec.seed = seed;
    rec.algorithm = "pair_dist";
    rec.cloudSize = n;
    rec.trialIndex = trialIdx;
    rec.noiseSigma = pair.noiseSigma;
    rec.diameterA = pair.diameterA;
    rec.deltaArea = pair.deltaArea;
    rec.aspectRho = pair.aspectRho;
    rec.threadsUsed = 1;

    if (n > cfg.smallMaxCloudSize)
    {
        rec.status = "unsupported";
        rec.detail = "Cloud size exceeds small-cloud limit (" + std::to_string(cfg.smallMaxCloudSize) + ")";
        rec.peakRssKb = readPeakRssKb();
        return rec;
    }

    try
    {
        auto tInitStart = std::chrono::steady_clock::now();
        AlignmentOptions opt = cfg.pairOpt;

        std::vector<std::string> symsA = pair.symbolsA;
        std::vector<std::string> symsB = pair.symbolsB;
        if (opt.requireSameSymbol)
        {
            opt.symbolsA = &symsA;
            opt.symbolsB = &symsB;
        }
        auto tInitEnd = std::chrono::steady_clock::now();
        rec.initMs = std::chrono::duration<double, std::milli>(tInitEnd - tInitStart).count();

        for (size_t w = 0; w < cfg.warmupRuns; ++w)
        {
            (void)CloudAlignmentEvaluator::alignAndEvaluate(pair.cloudA, pair.cloudB, opt);
        }

        const bool hasDeadline = (cfg.timeoutSec > 0.0 && cfg.timeoutSec < 1e7);
        const auto deadline = std::chrono::steady_clock::now() +
                              std::chrono::duration<double>(hasDeadline ? cfg.timeoutSec : 1e9);

        std::vector<double> timesMs;
        timesMs.reserve(5);
        AlignmentResult lastRes;

        const size_t timedRepeats = 3;
        for (size_t r = 0; r < timedRepeats; ++r)
        {
            if (hasDeadline && std::chrono::steady_clock::now() > deadline)
            {
                rec.status = "timeout";
                rec.detail = "Exceeded timeoutSec=" + std::to_string(cfg.timeoutSec);
                break;
            }
            auto t0 = std::chrono::steady_clock::now();
            lastRes = CloudAlignmentEvaluator::alignAndEvaluate(pair.cloudA, pair.cloudB, opt);
            auto t1 = std::chrono::steady_clock::now();
            timesMs.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());

            if (hasDeadline && std::chrono::steady_clock::now() > deadline)
            {
                rec.status = "timeout";
                rec.detail = "Exceeded timeoutSec=" + std::to_string(cfg.timeoutSec);
                break;
            }
        }

        if (!timesMs.empty())
        {
            computeRuntimeStats(timesMs, rec.runtimeMinMs, rec.runtimeMedianMs,
                                rec.runtimeMeanMs, rec.runtimeStdMs, rec.runtimeP90Ms);
            rec.lastRuntimeMs = timesMs.back();
        }

        if (rec.status != "timeout")
        {
            if (lastRes.success)
            {
                rec.status = "ok";
                rec.bottleneckDist = static_cast<double>(lastRes.bestBottleneck);
                rec.rotationFrobErr = frobeniusDiff3x3(lastRes.rotation, pair.gtRotation);
                rec.translationErr = vec3DiffNorm(lastRes.translation, pair.gtTranslation);
                rec.matchedCount = lastRes.matching.size();

                double maxMatchErr = 0.0;
                for (size_t i = 0; i < lastRes.matching.size() && i < n; ++i)
                {
                    size_t mIdx = lastRes.matching[i];
                    if (mIdx < n)
                    {
                        float rx, ry, rz;
                        applyRigid3(lastRes.rotation, lastRes.translation,
                                    pair.cloudA[i].x, pair.cloudA[i].y, pair.cloudA[i].z,
                                    rx, ry, rz);
                        double dx = static_cast<double>(rx) - pair.cloudB[mIdx].x;
                        double dy = static_cast<double>(ry) - pair.cloudB[mIdx].y;
                        double dz = static_cast<double>(rz) - pair.cloudB[mIdx].z;
                        maxMatchErr = std::max(maxMatchErr, std::sqrt(dx * dx + dy * dy + dz * dz));
                    }
                }
                rec.matchingErr = maxMatchErr;
            }
            else
            {
                rec.status = "failed";
                rec.detail = "alignAndEvaluate returned success=false";
            }
        }
    }
    catch (const std::exception &ex)
    {
        rec.status = "error";
        rec.detail = ex.what();
    }
    catch (...)
    {
        rec.status = "error";
        rec.detail = "Unknown exception in pair_dist";
    }

    rec.peakRssKb = readPeakRssKb();
    return rec;
}

TrialRecord ScientificExperiments::evalBigAlignerDist(
    const std::string &expId,
    const std::string &category,
    uint64_t seed,
    size_t n,
    size_t trialIdx,
    const GeneratedPair &pair,
    const ExperimentConfig &cfg)
{
    TrialRecord rec;
    rec.experimentId = expId;
    rec.category = category;
    rec.seed = seed;
    rec.algorithm = "BigAlignerDist";
    rec.cloudSize = n;
    rec.trialIndex = trialIdx;
    rec.noiseSigma = pair.noiseSigma;
    rec.diameterA = pair.diameterA;
    rec.deltaArea = pair.deltaArea;
    rec.aspectRho = pair.aspectRho;

    try
    {
        auto tInitStart = std::chrono::steady_clock::now();
        BigAlignmentOptions opt = cfg.bigOpt;

        std::vector<std::string> symsA = pair.symbolsA;
        std::vector<std::string> symsB = pair.symbolsB;
        if (opt.requireSameSymbol)
        {
            opt.symbolsA = &symsA;
            opt.symbolsB = &symsB;
        }
        auto tInitEnd = std::chrono::steady_clock::now();
        rec.initMs = std::chrono::duration<double, std::milli>(tInitEnd - tInitStart).count();

        const size_t effectiveWarmups = (n >= 5000) ? 0 : cfg.warmupRuns;
        for (size_t w = 0; w < effectiveWarmups; ++w)
        {
            (void)BigCloudAlignmentEvaluator::alignAndEvaluate(pair.cloudA, pair.cloudB, opt);
        }

        const bool hasDeadline = (cfg.timeoutSec > 0.0 && cfg.timeoutSec < 1e7);
        const auto deadline = std::chrono::steady_clock::now() +
                              std::chrono::duration<double>(hasDeadline ? cfg.timeoutSec : 1e9);

        std::vector<double> timesMs;
        timesMs.reserve(5);
        BigAlignmentResult lastRes;

        const size_t timedRepeats = (n >= 5000) ? 1 : ((n >= 1000) ? 2 : 3);
        for (size_t r = 0; r < timedRepeats; ++r)
        {
            if (hasDeadline && std::chrono::steady_clock::now() > deadline)
            {
                rec.status = "timeout";
                rec.detail = "Exceeded timeoutSec=" + std::to_string(cfg.timeoutSec);
                break;
            }
            auto t0 = std::chrono::steady_clock::now();
            lastRes = BigCloudAlignmentEvaluator::alignAndEvaluate(pair.cloudA, pair.cloudB, opt);
            auto t1 = std::chrono::steady_clock::now();
            timesMs.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());

            if (hasDeadline && std::chrono::steady_clock::now() > deadline)
            {
                rec.status = "timeout";
                rec.detail = "Exceeded timeoutSec=" + std::to_string(cfg.timeoutSec);
                break;
            }
        }

        if (!timesMs.empty())
        {
            computeRuntimeStats(timesMs, rec.runtimeMinMs, rec.runtimeMedianMs,
                                rec.runtimeMeanMs, rec.runtimeStdMs, rec.runtimeP90Ms);
            rec.lastRuntimeMs = timesMs.back();
        }

        rec.candidatesGenerated = static_cast<long long>(lastRes.candidatesGenerated);
        rec.probeRejects = static_cast<long long>(lastRes.probeRejects);
        rec.fullSolves = static_cast<long long>(lastRes.fullSolves);
        rec.edgeCapHits = static_cast<long long>(lastRes.edgeCapHits);
        rec.finalWindow = static_cast<double>(lastRes.finalWindow);
        rec.threadsUsed = lastRes.threadsUsed;

        if (rec.status != "timeout")
        {
            if (lastRes.success)
            {
                rec.status = "ok";
                rec.bottleneckDist = static_cast<double>(lastRes.bestBottleneck);
                rec.rotationFrobErr = frobeniusDiff3x3(lastRes.rotation, pair.gtRotation);
                rec.translationErr = vec3DiffNorm(lastRes.translation, pair.gtTranslation);
                rec.matchedCount = lastRes.matching.size();

                double maxMatchErr = 0.0;
                for (size_t i = 0; i < lastRes.matching.size() && i < n; ++i)
                {
                    size_t mIdx = lastRes.matching[i];
                    if (mIdx < n)
                    {
                        float rx, ry, rz;
                        applyRigid3(lastRes.rotation, lastRes.translation,
                                    pair.cloudA[i].x, pair.cloudA[i].y, pair.cloudA[i].z,
                                    rx, ry, rz);
                        double dx = static_cast<double>(rx) - pair.cloudB[mIdx].x;
                        double dy = static_cast<double>(ry) - pair.cloudB[mIdx].y;
                        double dz = static_cast<double>(rz) - pair.cloudB[mIdx].z;
                        maxMatchErr = std::max(maxMatchErr, std::sqrt(dx * dx + dy * dy + dz * dz));
                    }
                }
                rec.matchingErr = maxMatchErr;
            }
            else
            {
                rec.status = "failed";
                rec.detail = lastRes.edgeCapHits > 0
                                 ? "Edge cap hit without valid match"
                                 : "alignAndEvaluate returned success=false";
            }
        }
    }
    catch (const std::exception &ex)
    {
        rec.status = "error";
        rec.detail = ex.what();
    }
    catch (...)
    {
        rec.status = "error";
        rec.detail = "Unknown exception in BigAlignerDist";
    }

    rec.peakRssKb = readPeakRssKb();
    return rec;
}

void ScientificExperiments::writeCsvHeaderIfNeeded(const std::string &path, bool &headerWritten)
{
    if (headerWritten)
        return;
    std::ofstream out(path, std::ios::out | std::ios::trunc);
    if (out.is_open())
    {
        out << "experiment_id,category,seed,algorithm,cloud_size,trial_index,distribution,"
               "noise_abs,noise_sigma,coord_scale,diameter_a,delta_area,aspect_rho,"
               "status,init_ms,runtime_min_ms,runtime_median_ms,runtime_mean_ms,"
               "runtime_std_ms,runtime_p90_ms,last_runtime_ms,bottleneck_dist,"
               "rotation_frob_err,translation_err,matching_err,matched_count,"
               "peak_rss_kb,candidates_generated,probe_rejects,full_solves,"
               "edge_cap_hits,final_window,threads_used,detail\n";
        out.flush();
        headerWritten = true;
    }
}

void ScientificExperiments::appendTrialRow(std::ofstream &out, const TrialRecord &r)
{
    if (!out.is_open())
        return;
    out << csvEscape(r.experimentId) << ","
        << csvEscape(r.category) << ","
        << r.seed << ","
        << csvEscape(r.algorithm) << ","
        << r.cloudSize << ","
        << r.trialIndex << ","
        << csvEscape(r.distribution) << ","
        << std::setprecision(10) << r.noiseLevel << ","
        << std::setprecision(10) << r.noiseSigma << ","
        << std::setprecision(10) << r.coordinateScale << ","
        << std::setprecision(10) << r.diameterA << ","
        << std::setprecision(10) << r.deltaArea << ","
        << std::setprecision(10) << r.aspectRho << ","
        << csvEscape(r.status) << ","
        << std::setprecision(6) << r.initMs << ","
        << std::setprecision(6) << r.runtimeMinMs << ","
        << std::setprecision(6) << r.runtimeMedianMs << ","
        << std::setprecision(6) << r.runtimeMeanMs << ","
        << std::setprecision(6) << r.runtimeStdMs << ","
        << std::setprecision(6) << r.runtimeP90Ms << ","
        << std::setprecision(6) << r.lastRuntimeMs << ","
        << std::setprecision(8) << r.bottleneckDist << ","
        << std::setprecision(8) << r.rotationFrobErr << ","
        << std::setprecision(8) << r.translationErr << ","
        << std::setprecision(8) << r.matchingErr << ","
        << r.matchedCount << ","
        << r.peakRssKb << ","
        << r.candidatesGenerated << ","
        << r.probeRejects << ","
        << r.fullSolves << ","
        << r.edgeCapHits << ","
        << std::setprecision(8) << r.finalWindow << ","
        << r.threadsUsed << ","
        << csvEscape(r.detail) << "\n";
}

void ScientificExperiments::writeMetadataCsv(
    const std::string &path,
    const ExperimentConfig &cfg,
    const std::string &startIsoUtc,
    const std::string &endIsoUtc,
    double totalElapsedSec,
    size_t smallRows,
    size_t largeRows)
{
    std::ofstream out(path, std::ios::out | std::ios::trunc);
    if (!out.is_open())
        return;

    auto joinVec = [](const auto &vec) {
        std::ostringstream oss;
        for (size_t i = 0; i < vec.size(); ++i) {
            oss << vec[i] << (i + 1 < vec.size() ? ";" : "");
        }
        return oss.str();
    };

    out << "key,value\n";
    out << "start_utc," << csvEscape(startIsoUtc) << "\n";
    out << "end_utc," << csvEscape(endIsoUtc) << "\n";
    out << "total_elapsed_sec," << std::fixed << std::setprecision(3) << totalElapsedSec << "\n";
    out << "phase," << csvEscape(cfg.phase) << "\n";
    out << "output_dir," << csvEscape(cfg.outputDir) << "\n";
    out << "master_seed," << cfg.seed << "\n";
    out << "noise_metric," << SyntheticMoleculeGenerator::noiseMetricName(cfg.noiseMetric) << "\n";
    out << "noise_mode,absolute\n";
    out << "small_sizes," << csvEscape(joinVec(cfg.smallSizes)) << "\n";
    out << "small_pairs_per_size," << cfg.smallPairsPerSize << "\n";
    out << "large_sizes," << csvEscape(joinVec(cfg.largeSizes)) << "\n";
    out << "large_max_reps," << cfg.largeMaxReps << "\n";
    out << "large_min_reps," << cfg.largeMinReps << "\n";
    out << "distributions," << csvEscape(joinVec(cfg.distributions)) << "\n";
    out << "noise_levels_abs," << csvEscape(joinVec(cfg.noiseLevels)) << "\n";
    out << "coordinate_scales," << csvEscape(joinVec(cfg.coordinateScales)) << "\n";
    out << "warmup_runs," << cfg.warmupRuns << "\n";
    out << "timeout_sec," << cfg.timeoutSec << "\n";
    out << "big_threads_opt," << cfg.bigOpt.threads << "\n";
    out << "big_batch_opt," << cfg.bigOpt.parallelBatch << "\n";
    out << "big_parmin_opt," << cfg.bigOpt.parallelMinPoints << "\n";
    out << "small_csv_rows," << smallRows << "\n";
    out << "large_csv_rows," << largeRows << "\n";
    out.flush();
}

void ScientificExperiments::writeSummaryStatisticsCsv(
    const std::string &path,
    const std::vector<TrialRecord> &allRecords)
{
    struct Key
    {
        std::string category;
        std::string algorithm;
        size_t cloudSize;
        std::string distribution;
        double noiseLevel;
        double coordinateScale;

        bool operator<(const Key &o) const
        {
            return std::tie(category, algorithm, cloudSize, distribution, noiseLevel, coordinateScale) <
                   std::tie(o.category, o.algorithm, o.cloudSize, o.distribution, o.noiseLevel, o.coordinateScale);
        }
    };

    std::map<Key, std::vector<const TrialRecord *>> groups;
    for (const auto &r : allRecords)
    {
        Key k{r.category, r.algorithm, r.cloudSize, r.distribution, r.noiseLevel, r.coordinateScale};
        groups[k].push_back(&r);
    }

    std::ofstream out(path, std::ios::out | std::ios::trunc);
    if (!out.is_open())
        return;

    out << "category,algorithm,cloud_size,distribution,noise_abs,coord_scale,"
           "total_runs,ok_count,failed_count,timeout_count,unsupported_count,error_count,"
           "runtime_min_ms,runtime_median_ms,runtime_mean_ms,runtime_std_ms,runtime_p90_ms,"
           "mean_rot_frob_err,mean_trans_err,mean_match_err,max_peak_rss_kb,speedup_vs_pair_dist\n";

    std::map<std::tuple<std::string, size_t, std::string, double, double>, double> pairDistMedians;
    for (const auto &[k, rows] : groups)
    {
        if (k.algorithm != "pair_dist")
            continue;
        std::vector<double> vals;
        for (const auto *r : rows)
        {
            if (r->status == "ok" && r->runtimeMedianMs > 0.0)
                vals.push_back(r->runtimeMedianMs);
        }
        if (!vals.empty())
        {
            std::sort(vals.begin(), vals.end());
            double med = (vals.size() % 2 == 1)
                             ? vals[vals.size() / 2]
                             : 0.5 * (vals[vals.size() / 2 - 1] + vals[vals.size() / 2]);
            pairDistMedians[{k.category, k.cloudSize, k.distribution, k.noiseLevel, k.coordinateScale}] = med;
        }
    }

    for (const auto &[k, rows] : groups)
    {
        size_t okCnt = 0, failCnt = 0, toCnt = 0, unsupCnt = 0, errCnt = 0;
        std::vector<double> rtSamples;
        double sumRot = 0.0, sumTrans = 0.0, sumMatch = 0.0;
        size_t accCnt = 0;
        long maxRss = -1;

        for (const auto *r : rows)
        {
            if (r->status == "ok") ++okCnt;
            else if (r->status == "failed") ++failCnt;
            else if (r->status == "timeout") ++toCnt;
            else if (r->status == "unsupported") ++unsupCnt;
            else ++errCnt;

            if (r->status == "ok" && r->runtimeMedianMs > 0.0)
                rtSamples.push_back(r->runtimeMedianMs);

            if (r->status == "ok")
            {
                if (r->rotationFrobErr >= 0.0) sumRot += r->rotationFrobErr;
                if (r->translationErr >= 0.0) sumTrans += r->translationErr;
                if (r->matchingErr >= 0.0) sumMatch += r->matchingErr;
                ++accCnt;
            }
            if (r->peakRssKb > maxRss)
                maxRss = r->peakRssKb;
        }

        double rMin = 0.0, rMed = 0.0, rMean = 0.0, rStd = 0.0, rP90 = 0.0;
        computeRuntimeStats(rtSamples, rMin, rMed, rMean, rStd, rP90);

        double meanRot = accCnt > 0 ? (sumRot / static_cast<double>(accCnt)) : -1.0;
        double meanTrans = accCnt > 0 ? (sumTrans / static_cast<double>(accCnt)) : -1.0;
        double meanMatch = accCnt > 0 ? (sumMatch / static_cast<double>(accCnt)) : -1.0;

        double speedup = -1.0;
        if (k.algorithm == "BigAlignerDist" && rMed > 0.0)
        {
            auto it = pairDistMedians.find({k.category, k.cloudSize, k.distribution, k.noiseLevel, k.coordinateScale});
            if (it != pairDistMedians.end() && it->second > 0.0)
                speedup = it->second / rMed;
        }

        out << csvEscape(k.category) << ","
            << csvEscape(k.algorithm) << ","
            << k.cloudSize << ","
            << csvEscape(k.distribution) << ","
            << std::setprecision(10) << k.noiseLevel << ","
            << std::setprecision(10) << k.coordinateScale << ","
            << rows.size() << ","
            << okCnt << "," << failCnt << "," << toCnt << "," << unsupCnt << "," << errCnt << ","
            << std::setprecision(6) << rMin << "," << rMed << "," << rMean << "," << rStd << "," << rP90 << ","
            << std::setprecision(8) << meanRot << "," << meanTrans << "," << meanMatch << ","
            << maxRss << ","
            << std::setprecision(6) << speedup << "\n";
    }
    out.flush();
}

bool ScientificExperiments::run(const ExperimentConfig &cfg)
{
    const auto wallStart = std::chrono::steady_clock::now();
    const std::string startUtc = nowIsoUtc();

    try
    {
        fs::create_directories(cfg.outputDir);
    }
    catch (const std::exception &ex)
    {
        std::cerr << "[ScientificExperiments] Failed to create output directory '"
                  << cfg.outputDir << "': " << ex.what() << "\n";
        return false;
    }

    const fs::path outDir(cfg.outputDir);
    const std::string smallCsvPath = (outDir / "small_cloud_results.csv").string();
    const std::string largeCsvPath = (outDir / "large_cloud_results.csv").string();
    const std::string metaCsvPath = (outDir / "experiment_metadata.csv").string();
    const std::string summaryCsvPath = (outDir / "summary_statistics.csv").string();

    std::cout << "\n=======================================================\n";
    std::cout << "  Scientific Experiments Benchmark Suite\n";
    std::cout << "=======================================================\n";
    std::cout << "  Phase      : " << cfg.phase << "\n";
    std::cout << "  Output Dir : " << fs::absolute(outDir).string() << "\n";
    std::cout << "  Noise Mode : ABSOLUTE (coordinate units)\n";
    std::cout << "  CSV Files  :\n";
    std::cout << "    - Small Clouds: " << smallCsvPath << "\n";
    std::cout << "    - Large Clouds: " << largeCsvPath << "\n";
    std::cout << "    - Metadata    : " << metaCsvPath << "\n";
    std::cout << "    - Summary     : " << summaryCsvPath << "\n";
    std::cout << "=======================================================\n\n" << std::flush;

    bool smallHeaderWritten = false;
    bool largeHeaderWritten = false;
    writeCsvHeaderIfNeeded(smallCsvPath, smallHeaderWritten);
    writeCsvHeaderIfNeeded(largeCsvPath, largeHeaderWritten);

    std::ofstream smallOut(smallCsvPath, std::ios::out | std::ios::app);
    std::ofstream largeOut(largeCsvPath, std::ios::out | std::ios::app);

    size_t smallRows = 0;
    size_t largeRows = 0;
    std::vector<TrialRecord> allRecords;

    const bool runSmall = (cfg.phase == "small" || cfg.phase == "all");
    const bool runLarge = (cfg.phase == "large" || cfg.phase == "all");
    const bool runAblations = (cfg.phase == "ablations" || cfg.phase == "all");
    const bool runLargeNoise = (cfg.phase == "large_noise" || cfg.phase == "big_noise" || cfg.phase == "standard_large");

    std::string primaryDist = cfg.distributions.empty() ? "uniform_cube" : cfg.distributions.front();
    double primaryNoise = cfg.noiseLevels.empty() ? 0.01 : cfg.noiseLevels[std::min<size_t>(3, cfg.noiseLevels.size() - 1)];
    double primaryScale = cfg.coordinateScales.empty() ? 1.0 : cfg.coordinateScales.front();

    auto recordSmall = [&](TrialRecord r, const std::string &dist, double absNoise, double scale) {
        r.distribution = dist;
        r.noiseLevel = absNoise;
        r.coordinateScale = scale;
        appendTrialRow(smallOut, r);
        smallOut.flush();
        allRecords.push_back(std::move(r));
        ++smallRows;
    };

    auto recordLarge = [&](TrialRecord r, const std::string &dist, double absNoise, double scale) {
        r.distribution = dist;
        r.noiseLevel = absNoise;
        r.coordinateScale = scale;
        appendTrialRow(largeOut, r);
        largeOut.flush();
        allRecords.push_back(std::move(r));
        ++largeRows;
    };

    uint64_t stepCounter = 1;

    // 1. Small-cloud experiments
    if (runSmall)
    {
        std::cout << "[ScientificExperiments] Running small-cloud experiments ("
                  << cfg.smallSizes.size() << " sizes, " << cfg.smallPairsPerSize << " pairs each)...\n" << std::flush;
        for (size_t sIdx = 0; sIdx < cfg.smallSizes.size(); ++sIdx)
        {
            const size_t n = cfg.smallSizes[sIdx];
            std::cout << ">>> [Small " << (sIdx + 1) << "/" << cfg.smallSizes.size()
                      << "] N = " << n << " (" << cfg.smallPairsPerSize << " pairs)...\n" << std::flush;

            for (size_t t = 0; t < cfg.smallPairsPerSize; ++t)
            {
                const std::string &dist = cfg.distributions[t % cfg.distributions.size()];
                const double absNoise = cfg.noiseLevels[(t / cfg.distributions.size()) % cfg.noiseLevels.size()];
                const uint64_t trialSeed = cfg.seed ^ (stepCounter++ * 0x9E3779B97F4A7C15ULL);

                GeneratedPair pair = generateSyntheticPair(
                    n, dist, absNoise, primaryScale, trialSeed,
                    cfg.noiseMetric, cfg.pairOpt.requireSameSymbol || cfg.bigOpt.requireSameSymbol);

                if (cfg.storeInDataset && t == 0)
                {
                    std::vector<AtomRecord> atomsA(n);
                    for (size_t i = 0; i < n; ++i)
                        atomsA[i] = {pair.symbolsA[i], pair.cloudA[i].x, pair.cloudA[i].y, pair.cloudA[i].z, 0.0};
                    m_store.addSyntheticEntry("exp_small_n" + std::to_string(n) + ".xyz",
                                              "ScientificExperiments small cloud", atomsA);
                }

                const std::string expId = "small_n" + std::to_string(n) + "_t" + std::to_string(t);
                TrialRecord recPair = evalPairDist(expId, "small", trialSeed, n, t, pair, cfg);
                TrialRecord recBig = evalBigAlignerDist(expId, "small", trialSeed, n, t, pair, cfg);
                recordSmall(recPair, dist, absNoise, primaryScale);
                recordSmall(recBig, dist, absNoise, primaryScale);

                if ((t + 1) % 50 == 0 || (t + 1) == cfg.smallPairsPerSize)
                {
                    std::cout << "  progress: " << (t + 1) << "/" << cfg.smallPairsPerSize
                              << " | pair_dist med: " << std::fixed << std::setprecision(2) << recPair.runtimeMedianMs << " ms"
                              << " | BigAligner med: " << recBig.runtimeMedianMs << " ms"
                              << " | Big status: " << recBig.status << "\n" << std::flush;
                }
            }
        }
    }

    // 2. Large-cloud experiments (Standard multi-distribution sweep)
    if (runLarge)
    {
        std::cout << "\n[ScientificExperiments] Running large-cloud experiments ("
                  << cfg.largeSizes.size() << " sizes)...\n" << std::flush;
        for (size_t sIdx = 0; sIdx < cfg.largeSizes.size(); ++sIdx)
        {
            const size_t n = cfg.largeSizes[sIdx];
            const size_t reps = computeLargeReps(n, cfg.largeMaxReps, cfg.largeMinReps);
            std::cout << "\n>>> [Large " << (sIdx + 1) << "/" << cfg.largeSizes.size()
                      << "] Size N = " << n << " (" << reps << " repetitions)\n" << std::flush;

            for (size_t t = 0; t < reps; ++t)
            {
                const std::string &dist = cfg.distributions[t % cfg.distributions.size()];
                const uint64_t trialSeed = cfg.seed ^ (stepCounter++ * 0xBF58476D1CE4E5B9ULL);

                GeneratedPair pair = generateSyntheticPair(
                    n, dist, primaryNoise, primaryScale, trialSeed,
                    cfg.noiseMetric, cfg.pairOpt.requireSameSymbol || cfg.bigOpt.requireSameSymbol);

                const std::string expId = "large_n" + std::to_string(n) + "_t" + std::to_string(t);

                if (cfg.runPairDistOnLarge)
                {
                    TrialRecord recPair = evalPairDist(expId, "large", trialSeed, n, t, pair, cfg);
                    recordLarge(recPair, dist, primaryNoise, primaryScale);
                }

                TrialRecord recBig = evalBigAlignerDist(expId, "large", trialSeed, n, t, pair, cfg);
                recordLarge(recBig, dist, primaryNoise, primaryScale);

                std::cout << "  [" << (t + 1) << "/" << reps << "] "
                          << "dist=" << std::left << std::setw(16) << dist << " | "
                          << "runtime: " << std::right << std::fixed << std::setprecision(2)
                          << std::setw(8) << recBig.runtimeMedianMs << " ms | "
                          << "status: " << std::setw(4) << recBig.status << " | "
                          << "bottleneck: " << std::setprecision(5) << recBig.bottleneckDist << " | "
                          << "RAM: " << (recBig.peakRssKb > 0 ? std::to_string(recBig.peakRssKb / 1024) + " MB" : "N/A")
                          << "\n" << std::flush;
            }
        }
    }

    // 3. Dedicated Large Standard Clouds 2D Sweep: Sizes (N) x Absolute Noise Levels
    if (runLargeNoise)
    {
        const std::string stdDist = cfg.distributions.empty() ? "uniform_cube" : cfg.distributions.front();

        std::cout << "\n=======================================================\n";
        std::cout << "  Large Standard Cloud 2D Benchmark (Sizes x Absolute Noise Levels)\n";
        std::cout << "  Algorithm: BigCloudAlignmentEvaluator (ONLY)\n";
        std::cout << "  Cloud Type: " << stdDist << " (Independent 3D points)\n";
        std::cout << "  Sizes N: " << cfg.largeSizes.size() << " levels\n";
        std::cout << "  Noise:   " << cfg.noiseLevels.size() << " levels\n";
        std::cout << "=======================================================\n\n" << std::flush;

        for (size_t sIdx = 0; sIdx < cfg.largeSizes.size(); ++sIdx)
        {
            const size_t n = cfg.largeSizes[sIdx];
            const size_t reps = computeLargeReps(n, cfg.largeMaxReps, cfg.largeMinReps);

            std::cout << "\n>>> [Size " << (sIdx + 1) << "/" << cfg.largeSizes.size()
                      << "] N = " << n << " (" << reps << " repetitions per noise level)\n" << std::flush;

            for (double absNoise : cfg.noiseLevels)
            {
                std::cout << "  -- Testing noise_abs = " << std::fixed << std::setprecision(5) << absNoise << " --\n" << std::flush;

                for (size_t t = 0; t < reps; ++t)
                {
                    const uint64_t trialSeed = cfg.seed ^ (stepCounter++ * 0x7F4A7C159E3779B9ULL);

                    GeneratedPair pair = generateSyntheticPair(
                        n, stdDist, absNoise, primaryScale, trialSeed,
                        cfg.noiseMetric, cfg.bigOpt.requireSameSymbol);

                    const std::string expId = "std_n" + std::to_string(n) + "_noise" + std::to_string(absNoise) + "_t" + std::to_string(t);

                    TrialRecord recBig = evalBigAlignerDist(expId, "large_noise_sweep", trialSeed, n, t, pair, cfg);
                    recordLarge(recBig, stdDist, absNoise, primaryScale);

                    std::cout << "    [" << (t + 1) << "/" << reps << "] "
                              << "noise=" << std::setw(7) << absNoise << " | "
                              << "runtime: " << std::right << std::fixed << std::setprecision(2)
                              << std::setw(8) << recBig.runtimeMedianMs << " ms | "
                              << "status: " << std::setw(4) << recBig.status << " | "
                              << "bottleneck: " << std::setprecision(5) << recBig.bottleneckDist << " | "
                              << "rot_frob: " << std::setprecision(6) << recBig.rotationFrobErr << " | "
                              << "RAM: " << (recBig.peakRssKb > 0 ? std::to_string(recBig.peakRssKb / 1024) + " MB" : "N/A")
                              << "\n" << std::flush;
                }
            }
        }
    }

    // 4. Targeted ablation experiments
    if (runAblations)
    {
        std::cout << "\n[ScientificExperiments] Running targeted ablation experiments...\n" << std::flush;

        // 4a. Noise level ablation
        std::cout << ">>> Ablation: Noise levels sweep...\n" << std::flush;
        for (double absNoise : cfg.noiseLevels)
        {
            for (size_t t = 0; t < 5; ++t)
            {
                const uint64_t trialSeed = cfg.seed ^ (stepCounter++ * 0x94D049BB133111EBULL);
                GeneratedPair pair = generateSyntheticPair(
                    32, primaryDist, absNoise, primaryScale, trialSeed,
                    cfg.noiseMetric, cfg.pairOpt.requireSameSymbol || cfg.bigOpt.requireSameSymbol);
                const std::string expId = "abl_noise_t" + std::to_string(t);
                TrialRecord recPair = evalPairDist(expId, "ablation_noise", trialSeed, 32, t, pair, cfg);
                TrialRecord recBig = evalBigAlignerDist(expId, "ablation_noise", trialSeed, 32, t, pair, cfg);
                recordSmall(recPair, primaryDist, absNoise, primaryScale);
                recordSmall(recBig, primaryDist, absNoise, primaryScale);
            }
            std::cout << "  noise=" << absNoise << " done\n" << std::flush;
        }

        // 4b. Degeneracy ablation
        std::cout << ">>> Ablation: Geometric degeneracy sweep...\n" << std::flush;
        const std::vector<std::string> degDists = {"nearly_collinear", "nearly_planar", "general"};
        for (const auto &dd : degDists)
        {
            for (size_t t = 0; t < 5; ++t)
            {
                const uint64_t trialSeed = cfg.seed ^ (stepCounter++ * 0xD6E8FEB86659FD93ULL);
                GeneratedPair pair = generateSyntheticPair(
                    32, dd, 0.001, primaryScale, trialSeed,
                    cfg.noiseMetric, cfg.pairOpt.requireSameSymbol || cfg.bigOpt.requireSameSymbol);
                const std::string expId = "abl_deg_" + dd + "_t" + std::to_string(t);
                TrialRecord recPair = evalPairDist(expId, "ablation_degeneracy", trialSeed, 32, t, pair, cfg);
                TrialRecord recBig = evalBigAlignerDist(expId, "ablation_degeneracy", trialSeed, 32, t, pair, cfg);
                recordSmall(recPair, dd, 0.001, primaryScale);
                recordSmall(recBig, dd, 0.001, primaryScale);
            }
            std::cout << "  degeneracy=" << dd << " done\n" << std::flush;
        }

        // 4c. Coordinate scale ablation
        std::cout << ">>> Ablation: Coordinate scaling sweep...\n" << std::flush;
        for (double sc : cfg.coordinateScales)
        {
            for (size_t t = 0; t < 5; ++t)
            {
                const uint64_t trialSeed = cfg.seed ^ (stepCounter++ * 0xA5A3564E27F8862DULL);
                GeneratedPair pair = generateSyntheticPair(
                    32, primaryDist, 0.001, sc, trialSeed,
                    cfg.noiseMetric, cfg.pairOpt.requireSameSymbol || cfg.bigOpt.requireSameSymbol);
                const std::string expId = "abl_scale_t" + std::to_string(t);
                TrialRecord recPair = evalPairDist(expId, "ablation_scale", trialSeed, 32, t, pair, cfg);
                TrialRecord recBig = evalBigAlignerDist(expId, "ablation_scale", trialSeed, 32, t, pair, cfg);
                recordSmall(recPair, primaryDist, 0.001, sc);
                recordSmall(recBig, primaryDist, 0.001, sc);
            }
            std::cout << "  scale=" << sc << " done\n" << std::flush;
        }
    }

    smallOut.close();
    largeOut.close();

    const auto wallEnd = std::chrono::steady_clock::now();
    const std::string endUtc = nowIsoUtc();
    const double totalElapsedSec = std::chrono::duration<double>(wallEnd - wallStart).count();

    writeMetadataCsv(metaCsvPath, cfg, startUtc, endUtc, totalElapsedSec, smallRows, largeRows);
    writeSummaryStatisticsCsv(summaryCsvPath, allRecords);

    std::cout << "\n[ScientificExperiments] Completed in " << std::fixed << std::setprecision(2)
              << totalElapsedSec << " s.\n";
    std::cout << "[ScientificExperiments] All CSVs written and flushed to: " << cfg.outputDir << "\n\n";
    return true;
}