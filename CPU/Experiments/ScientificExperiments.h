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
    // Supported: "all", "small", "large", "ablations", "large_noise" (or "big_noise", "standard_large")
    std::string phase = "all"; 
    std::string outputDir = "./benchmark_results";
    uint64_t seed = 20261130ULL;

    // Small-cloud settings
    std::vector<size_t> smallSizes = {4, 8, 12, 16, 24, 32, 48, 64};
    size_t smallPairsPerSize = 1000;
    size_t smallMaxCloudSize = 64;

    // Large-cloud settings
    std::vector<size_t> largeSizes = {
        100, 250, 500, 1000, 2500, 5000, 10000,
        25000, 50000, 100000, 250000, 500000, 1000000
    };
    size_t largeMaxReps = 10;
    size_t largeMinReps = 1;

    // Standard distributions (defaults to uniform random cube if running standard noise sweep)
    std::vector<std::string> distributions = {
        "uniform_cube",
        "uniform_sphere",
        "gaussian",
        "general"
    };
    std::vector<double> noiseLevels = {0.0, 0.0001, 0.001, 0.01, 0.05, 0.1};
    std::vector<double> coordinateScales = {1.0};

    // Execution & safety controls
    size_t warmupRuns = 1;
    double timeoutSec = 0.0; // 0.0 = disabled / infinite timeout by default
    size_t flushEveryRows = 25;
    bool runPairDistOnLarge = false; 
    bool storeInDataset = false;
    SyntheticMoleculeGenerator::NoiseMetric noiseMetric = SyntheticMoleculeGenerator::NoiseMetric::L2;

    AlignmentOptions pairOpt;
    BigAlignmentOptions bigOpt;
};

struct TrialRecord
{
    std::string experimentId;
    std::string category; 
    uint64_t seed = 0;
    std::string algorithm; 
    size_t cloudSize = 0;
    size_t trialIndex = 0;
    std::string distribution;
    double noiseLevel = 0.0; 
    double noiseSigma = 0.0; 
    double coordinateScale = 1.0;
    double diameterA = 0.0;
    double deltaArea = 0.0; 
    double aspectRho = 0.0; 

    std::string status; 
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
        std::vector<size_t> gtPermAtoB;
    };

    static GeneratedPair generateSyntheticPair(
        size_t n,
        const std::string &distribution,
        double absNoise, // Updated from relNoise to absNoise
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