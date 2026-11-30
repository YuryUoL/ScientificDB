#pragma once

#include <string>
#include <vector>
#include <cstdint>
#include <cstddef>
#include "CPU/MolecularDatasetStore.h"
#include "CPU/Aligners/CloudAlignmentEvaluator.h"
#include "CPU/Aligners/BigCloudAlignmentEvaluator.h"
#include "CPU/SyntheticMoleculeGenerator.h"

struct ExperimentConfig
{
    std::string phase = "all"; // "small", "large", "ablations", "all"
    std::string outputDir = "./benchmark_results";
    uint64_t seed = 20261130ULL;

    // Small-cloud settings
    std::vector<size_t> smallSizes = {4, 8, 12, 16, 24, 32, 48, 64};
    size_t smallPairsPerSize = 1000;
    size_t smallMaxCloudSize = 64; // Guard threshold for CloudAlignmentEvaluator

    // Large-cloud settings
    std::vector<size_t> largeSizes = {
        100, 250, 500, 1000, 2500, 5000, 10000,
        25000, 50000, 100000, 250000, 500000, 1000000
    };
    size_t largeMaxReps = 100;
    size_t largeMinReps = 3;

    // Distributions & noise levels (scaled relative to cloud diameter)
    // Supported: uniform_cube, uniform_sphere, gaussian, multi_cluster,
    //            nearly_planar, nearly_collinear, general
    std::vector<std::string> distributions = {
        "uniform_cube",
        "uniform_sphere",
        "gaussian",
        "multi_cluster",
        "nearly_planar",
        "nearly_collinear",
        "general"
    };
    std::vector<double> noiseLevels = {0.0, 0.0001, 0.001, 0.01, 0.05, 0.1};
    std::vector<double> coordinateScales = {1.0};

       // Execution & safety controls
    size_t warmupRuns = 1;          // Lowered from 2 -> 1
    double timeoutSec = 30.0;
    size_t flushEveryRows = 25;
    bool runPairDistOnLarge = false; // Only run BigAlignerDist on large clouds
    bool storeInDataset = false;    // Optional: also push sample clouds into MolecularDatasetStore
    SyntheticMoleculeGenerator::NoiseMetric noiseMetric = SyntheticMoleculeGenerator::NoiseMetric::L2;

    // Pass-through options for both evaluators
    AlignmentOptions pairOpt;
    BigAlignmentOptions bigOpt;
};

struct TrialRecord
{
    std::string experimentId;
    std::string category; // "small", "large", "ablation_noise", "ablation_degeneracy", "ablation_dist", "ablation_scale"
    uint64_t seed = 0;
    std::string algorithm; // "pair_dist" or "BigAlignerDist"
    size_t cloudSize = 0;
    size_t trialIndex = 0;
    std::string distribution;
    double noiseLevel = 0.0; // Relative to diameter
    double noiseSigma = 0.0; // Actual perturbation scale applied
    double coordinateScale = 1.0;
    double diameterA = 0.0;
    double deltaArea = 0.0; // Geometric degeneracy metric Delta A
    double aspectRho = 0.0; // Geometric degeneracy / spread ratio rho

    std::string status; // "ok", "failed", "timeout", "unsupported", "error"
    std::string detail;
    double initMs = 0.0;
    double runtimeMinMs = 0.0;
    double runtimeMedianMs = 0.0;
    double runtimeMeanMs = 0.0;
    double runtimeStdMs = 0.0;
    double runtimeP90Ms = 0.0;
    double lastRuntimeMs = 0.0;

    double bottleneckDist = -1.0;
    double rotationFrobErr = -1.0;
    double translationErr = -1.0;
    double matchingErr = -1.0;
    size_t matchedCount = 0;
    long peakRssKb = 0;

    long long candidatesGenerated = -1;
    long long probeRejects = -1;
    long long fullSolves = -1;
    long long edgeCapHits = -1;
    double finalWindow = -1.0;
    int threadsUsed = 1;
};

class ScientificExperiments
{
public:
    explicit ScientificExperiments(MolecularDatasetStore &store);

    bool run(const ExperimentConfig &cfg);

private:
    MolecularDatasetStore &m_store;

    struct GeneratedPair
    {
        std::vector<CloudAlignmentEvaluator::Point3F> cloudA;
        std::vector<CloudAlignmentEvaluator::Point3F> cloudB;
        std::vector<std::string> symbolsA;
        std::vector<std::string> symbolsB;
        double diameterA = 0.0;
        double deltaArea = 0.0;
        double aspectRho = 0.0;
        double noiseSigma = 0.0;
        float gtRotation[9] = {1,0,0, 0,1,0, 0,0,1};
        float gtTranslation[3] = {0,0,0};
        std::vector<size_t> gtPermAtoB; // gtPermAtoB[i] = index in B corresponding to A[i]
    };

    static GeneratedPair generateSyntheticPair(
        size_t n,
        const std::string &distribution,
        double relNoise,
        double coordScale,
        uint64_t seed,
        SyntheticMoleculeGenerator::NoiseMetric metric,
        bool requireSameSymbol);

    static size_t computeLargeReps(size_t n, size_t maxReps, size_t minReps);
    static long readPeakRssKb();
    static void computeRuntimeStats(const std::vector<double> &samplesMs,
                                    double &minMs, double &medMs, double &meanMs,
                                    double &stdMs, double &p90Ms);

    TrialRecord evalPairDist(const std::string &expId,
                             const std::string &category,
                             uint64_t seed,
                             size_t n,
                             size_t trialIdx,
                             const GeneratedPair &pair,
                             const ExperimentConfig &cfg);

    TrialRecord evalBigAlignerDist(const std::string &expId,
                                   const std::string &category,
                                   uint64_t seed,
                                   size_t n,
                                   size_t trialIdx,
                                   const GeneratedPair &pair,
                                   const ExperimentConfig &cfg);

    static void writeCsvHeaderIfNeeded(const std::string &path, bool &headerWritten);
    static void appendTrialRow(std::ofstream &out, const TrialRecord &r);
    static void writeMetadataCsv(const std::string &path,
                                 const ExperimentConfig &cfg,
                                 const std::string &startIsoUtc,
                                 const std::string &endIsoUtc,
                                 double totalElapsedSec,
                                 size_t smallRows,
                                 size_t largeRows);
    static void writeSummaryStatisticsCsv(const std::string &path,
                                          const std::vector<TrialRecord> &allRecords);
};