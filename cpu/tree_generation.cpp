/**
 * cpu/tree_generation.cpp
 *
 * DIPPER CPU main entry point. Same pipeline as GPU (tree_generation.cu): supports
 * distance matrix, unaligned/aligned FASTA; placement (exact/k-closest), conventional NJ,
 * divide-and-conquer. Uses TBB for parallelism and CPU implementations of MASH/MSA/placement.
 * Optional --threads and --no-shuffle.
 */

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <boost/program_options.hpp>
#include "../src/kseq.h"
#include "zlib.h"
#include <tbb/tbb.h>
#include <tbb/parallel_for.h>
#include <tbb/global_control.h>
#include "../src/version.hpp"

#ifndef TWOBITCOMPRESSOR_HPP
#include "../src/twoBitCompressor.hpp"
#endif

#ifndef FOURBITCOMPRESSOR_HPP
#include "../src/fourBitCompressor.hpp"
#endif

#ifndef MSA_FILTER_HPP
#include "../src/msa_filter.hpp"
#endif

#ifndef MASHPL_HPP
#include "mash_placement.hpp"
#endif

namespace po = boost::program_options;

KSEQ_INIT2(, gzFile, gzread)

po::options_description mainDesc("DIPPER Command Line Arguments");

/** Define and register all command-line options. */
void parseArguments(int argc, char **argv)
{
    po::options_description requiredDesc("Required Options");
    requiredDesc.add_options()("input-format,i", po::value<std::string>()->required(),
                               "Input format:\n"
                               "  d - distance matrix in PHYLIP format\n"
                               "  r - unaligned sequences in FASTA format\n"
                               "  m - aligned sequences in FASTA format")

        ("input-file,I", po::value<std::string>()->required(),
         "Input file path:\n"
         "  PHYLIP format for distance matrix\n"
         "  FASTA format for aligned or unaligned sequences")

            ("output-file,O", po::value<std::string>()->required(),
             "Output file path");

    po::options_description optionalDesc("Optional Options");
    optionalDesc.add_options()("output-format,o", po::value<std::string>(),
                               "Output format:\n"
                               "  t - phylogenetic tree in Newick format (default)\n"
                               "  d - distance matrix in PHYLIP format (coming soon)")

        ("algorithm,m", po::value<std::string>(),
         "Algorithm selection:\n"
         "  0 - default mode\n"
         "  1 - force placement\n"
         "  2 - force conventional NJ\n"
         "  3 - force divide-and-conquer")

            ("K-closest,K", po::value<std::string>(),
             "Placement mode:\n"
             "  -1 - exact mode\n"
             "  10 - default")

                ("kmer-size,k", po::value<std::string>(),
                 "K-mer size:\n"
                 "  Valid range: 2-15 (default: 15)")

                    ("sketch-size,s", po::value<std::string>(),
                     "Sketch size (default: 1000)")

                        ("distance-type,d", po::value<std::string>(),
                         "Distance type to calculate:\n"
                         "  1 - uncorrected\n"
                         "  2 - JC (default)\n"
                         "  3 - Tajima-Nei\n"
                         "  4 - K2P\n"
                         "  5 - Tamura\n"
                         "  6 - Jinnei\n"
                         "  7 - GTR maximum likelihood (aligned DNA; requires --gtr-model)")

                            ("gtr-model", po::value<std::string>(),
                             "Fixed GTR model for -d 7, e.g.\n"
                             "  'GTR{AC,AG,AT,CG,CT}+F{A,C,G,T}' (GT = 1)\n"
                             "  optionally +G4{alpha} (discrete gamma, mean rates) and +I{p};\n"
                             "  RAxML-NG .bestModel syntax ('/', 6 rates, +FO, +G4m) is accepted")

                            ("add,a",
                             "Add query to backbone using k-closest placement")

                                ("protein,p",
                                 "Input sequences are protein sequences (default: DNA/RNA sequences)")

                                ("protein-full",
                                 "For unaligned protein sequences (-i r -p): use full 20-amino-acid alphabet with 8-bit encoding (default: 4-group reduced Dayhoff alphabet)")

                                ("protein-murphy8",
                                 "For unaligned protein sequences (-i r -p): use 8-state Murphy alphabet with 3-bit encoding")

                                ("murphy8",
                                 "Alias for --protein-murphy8")

                                ("protein-reduced",
                                 "For unaligned protein sequences (-i r -p): use 4-group reduced Dayhoff alphabet (default)")

                                ("input-tree,t", po::value<std::string>(),
                                 "Input backbone tree (Newick format), required with --add option")

                                    ("threads,T", po::value<int>(),
                                     "Number of CPU threads. Default: all available threads.")

                                    ("trim-gaps", po::value<double>()->default_value(0.99),
                                     "Trim aligned MSA columns with gap proportion >= threshold (default: 0.99). Set >1.0 to disable.")

                                    ("no-trim",
                                     "Disable gappy column trimming for aligned MSA input.")

                                        ("no-shuffle",
                                         "Disable random shuffling to ensure deterministic and reproducible results.")

                                            ("help,h",
                                             "Print this help message")

                                                ("version,v", "Print DIPPER version");

    mainDesc.add(requiredDesc).add(optionalDesc);
}

/** Read FASTA into seqs/names using nameToIdx for backbone order (--add). */
void readAllSequences(po::variables_map &vm, std::vector<std::string> &seqs, std::vector<std::string> &names, std::unordered_map<std::string, int> &nameToIdx)
{
    auto seqReadStart = std::chrono::high_resolution_clock::now();
    std::string seqFileName = vm["input-file"].as<std::string>();

    gzFile f_rd = gzopen(seqFileName.c_str(), "r");
    if (!f_rd)
    {
        fprintf(stderr, "ERROR: cant open file: %s\n", seqFileName.c_str());
        exit(1);
    }

    kseq_t *kseq_rd = kseq_init(f_rd);

    seqs.resize(names.size());

    while (kseq_read(kseq_rd) >= 0)
    {
        size_t seqLen = kseq_rd->seq.l;
        if (nameToIdx.find(std::string(kseq_rd->name.s, kseq_rd->name.l)) == nameToIdx.end())
        {
            seqs.push_back(std::string(kseq_rd->seq.s, seqLen));
            names.push_back(std::string(kseq_rd->name.s, kseq_rd->name.l));
        }
        else
        {
            int id = nameToIdx[std::string(kseq_rd->name.s, kseq_rd->name.l)];
            seqs[id] = std::string(kseq_rd->seq.s, seqLen);
        }
    }

    auto seqReadEnd = std::chrono::high_resolution_clock::now();
    std::chrono::nanoseconds seqReadTime = seqReadEnd - seqReadStart;
}

/** Read FASTA from input-file into seqs and names (order preserved). */
void readSequences(po::variables_map &vm, std::vector<std::string> &seqs, std::vector<std::string> &names)
{
    auto seqReadStart = std::chrono::high_resolution_clock::now();
    std::string seqFileName = vm["input-file"].as<std::string>();

    gzFile f_rd = gzopen(seqFileName.c_str(), "r");
    if (!f_rd)
    {
        fprintf(stderr, "ERROR: cant open file: %s\n", seqFileName.c_str());
        exit(1);
    }

    kseq_t *kseq_rd = kseq_init(f_rd);

    while (kseq_read(kseq_rd) >= 0)
    {
        size_t seqLen = kseq_rd->seq.l;
        seqs.push_back(std::string(kseq_rd->seq.s, seqLen));
        names.push_back(std::string(kseq_rd->name.s, kseq_rd->name.l));
    }

    auto seqReadEnd = std::chrono::high_resolution_clock::now();
    std::chrono::nanoseconds seqReadTime = seqReadEnd - seqReadStart;
}

int main(int argc, char **argv)
{
    auto inputStart = std::chrono::high_resolution_clock::now();

    parseArguments(argc, argv);

    po::variables_map vm;

    try
    {
        po::store(po::command_line_parser(argc, argv).options(mainDesc).run(), vm);
        po::notify(vm);
    }
    catch (std::exception &e)
    {
        if (vm.count("help"))
        {
            std::cerr << mainDesc << std::endl;
            return 0;
        }
        else if (vm.count("version"))
        {
            std::cout << "DIPPER Version " << PROJECT_VERSION << std::endl;
            return 0;
        }
        std::cerr << "\033[31m" << e.what() << "\033[0m" << std::endl;
        std::cerr << mainDesc << std::endl;
        return 1;
    }

    /* --add: place queries onto backbone tree; input-tree required. */
    if (vm.count("add"))
    {
        if (!vm.count("input-tree"))
        {
            std::cerr << "\033[31m" << "Backbone tree (--input-tree/-t) is required with --add option" << "\033[0m" << std::endl;
            std::cerr << mainDesc << std::endl;
            return 1;
        }
    }

    // Kmer Size
    uint64_t k = 15;
    // try {k= (uint64_t)std::stoi(vm["kmer-size"].as<std::string>());}
    // catch(std::exception &e){}

    // Sketch Size
    uint64_t sketchSize = 1000;
    // try {sketchSize= (uint64_t)std::stoi(vm["sketch-size"].as<std::string>());}
    // catch(std::exception &e){}

    // Erroneous k-mer thresold
    uint64_t threshold = 1;
    // try {threshold= (uint64_t)std::stoi(vm["threshold"].as<std::string>());}
    // catch(std::exception &e){}

    uint64_t distanceType = 2;
    try
    {
        distanceType = (uint64_t)std::stoi(vm["distance-type"].as<std::string>());
    }
    catch (std::exception &e)
    {
    }

    std::string in = "r";
    try
    {
        in = vm["input-format"].as<std::string>();
    }
    catch (std::exception &e)
    {
    }

    std::string out = "t";
    try
    {
        out = vm["output-format"].as<std::string>();
    }
    catch (std::exception &e)
    {
    }

    std::string algo = "0";
    try
    {
        algo = vm["algorithm"].as<std::string>();
    }
    catch (std::exception &e)
    {
    }

    std::string placemode = "10";
    try
    {
        placemode = vm["K-closest"].as<std::string>();
    }
    catch (std::exception &e)
    {
    }

    bool add = false;
    if (vm.count("add"))
        add = true;

    bool isProtein = (vm.count("protein") > 0);
    bool useFullProtein = (vm.count("protein-full") > 0);
    bool useMurphy8 = (vm.count("protein-murphy8") > 0 || vm.count("murphy8") > 0);
    bool useReducedProteinFlag = (vm.count("protein-reduced") > 0);

    if (useFullProtein && useMurphy8) {
        std::cerr << "ERROR: --protein-full and --protein-murphy8 are mutually exclusive.\n";
        return 1;
    }
    if (useFullProtein || useMurphy8 || useReducedProteinFlag) {
        isProtein = true;
    }

    bool useReducedProtein = false;
    if (isProtein) {
        if (useFullProtein) {
            useReducedProtein = false;
            useMurphy8 = false;
        } else if (useMurphy8) {
            useReducedProtein = false;
        } else {
            // Default for unaligned protein k-mer / mash mode is 4-group reduced Dayhoff alphabet
            useReducedProtein = true;
        }
    }

    if (isProtein && distanceType != 1 && distanceType != 2)
    {
        std::cerr << "ERROR: Incompatible distance type for protein sequences (-p/--protein).\n"
                  << "  Distance type specified: -d " << distanceType << "\n"
                  << "  Protein sequences only support:\n"
                  << "    -d 1 : Uncorrected p-distance\n"
                  << "    -d 2 : Kimura protein empirical distance (default)\n"
                  << "  Distance types 3-6 (Tajima-Nei, K2P, Tamura, Jin-Nei) are 4-state nucleotide models for DNA/RNA only.\n";
        return 1;
    }

    /* GTR distance (-d 7): aligned nucleotides with one fixed, user-supplied model. */
    MashPlacement::GtrParams gtrParams = {};
    {
        std::string gtrMessage;
        const bool hasGtrModel = vm.count("gtr-model") > 0;
        if (!MashPlacement::configureGtrDistance(distanceType, hasGtrModel,
                hasGtrModel ? vm["gtr-model"].as<std::string>() : std::string(),
                isProtein, in, gtrParams, gtrMessage)) {
            std::cerr << "ERROR: " << gtrMessage << "\n";
            return 1;
        }
        if (!gtrMessage.empty()) std::cerr << gtrMessage << "\n";
    }

    if (in == "r" && isProtein && useReducedProtein && k > 32) {
        std::cerr << "ERROR: Reduced protein mode supports k-mer size up to 32.\n";
        return 1;
    }
    if (in == "r" && isProtein && useMurphy8 && k > 21) {
        std::cerr << "ERROR: --protein-murphy8 supports k-mer size up to 21.\n";
        return 1;
    }

    std::string treeFile = "";
    try
    {
        treeFile = vm["input-tree"].as<std::string>();
    }
    catch (std::exception &e)
    {
    }
    if (add && treeFile == "")
    {
        std::cerr << "ERROR: Input tree file is required for adding query to a backbone tree.\n";
        return 1;
    }

    std::string outputFile = vm["output-file"].as<std::string>();
    std::ofstream output_(outputFile.c_str());

    // int device_id = 1;  // Use GPU 1 (second GPU)
    // cudaError_t err = cudaSetDevice(device_id);
    // if (err != cudaSuccess) {
    //     std::cerr << "Failed to set CUDA device: " << cudaGetErrorString(err) << std::endl;
    //     return -1;
    // }

    /* Algorithm thresholds: placement 30k--1M, divide-and-conquer above. */
    int placement_thr = 30000;
    int dc_thr = 1000000;

    int cpuThreads = (vm.count("threads")) ? vm["threads"].as<int>() : tbb::this_task_arena::max_concurrency();
    tbb::global_control init(tbb::global_control::max_allowed_parallelism, cpuThreads);
    printf("Maximum available CPU cores: %d. Using %d CPU cores.\n", tbb::this_task_arena::max_concurrency(), cpuThreads);

    MashPlacement::Param params(k, sketchSize, threshold, distanceType, in, out, cpuThreads);
    params.isProtein = isProtein;
    params.useReducedProtein = useReducedProtein;
    params.useMurphy8 = useMurphy8;
    params.gtr = gtrParams;
    params.gtrReady = (distanceType == DIST_GTR);

    if (add)
    {
        /* Load backbone tree, build name/index mapping, then add queries (2-bit or 4-bit). */
        std::ifstream treeFileStream(treeFile);
        if (!treeFileStream)
        {
            std::cerr << "ERROR: Unable to open input tree file: " << treeFile << "\n";
            return 1;
        }
        std::vector<std::string> seqs, names, namesDump;
        readSequences(vm, seqs, namesDump);
        if (in == "m" && !vm.count("no-trim"))
        {
            double trimGaps = vm["trim-gaps"].as<double>();
            MsaFilter::trimGappyColumns(seqs, trimGaps, isProtein);
        }
        std::cerr << "Read " << seqs.size() << " sequences from input file.\n";
        assert(seqs.size() > 0 && "No sequences found in the input file.");

        std::string newickTree;
        std::getline(treeFileStream, newickTree);
        Tree *t = new Tree(newickTree, namesDump.size());
        std::cerr << "Tree loaded successfully with " << t->allNodes.size() << " nodes and root " << t->root->name << ".\n";
        size_t backboneSize = t->m_numLeaves;
        size_t numSequences = seqs.size();

        std::unordered_map<int, int> idMap;

        names.resize(backboneSize);
        for (int i = 0; i < numSequences; i++)
        {
            if (t->allNodes.find(namesDump[i]) == t->allNodes.end())
            {
                names.push_back(namesDump[i]);
                idMap[i] = names.size() - 1;
            }
            else
            {
                names[t->allNodes[namesDump[i]]->idx] = namesDump[i];
                idMap[i] = t->allNodes[namesDump[i]]->idx;
            }
        }

        /* Unaligned: 2-bit compress, MASH sketches, k-closest placement onto backbone. */
        if (in == "r" && out == "t")
        {
            uint64_t **twoBitCompressedSeqs = new uint64_t *[numSequences];
            uint64_t *seqLengths = new uint64_t[numSequences];
            tbb::parallel_for(tbb::blocked_range<int>(0, numSequences), [&](tbb::blocked_range<int> range)
                              {
            for (int idx_= range.begin(); idx_ < range.end(); ++idx_) {
                uint64_t i = static_cast<uint64_t>(idx_);
                uint64_t twoBitCompressedSize = (isProtein && !useReducedProtein && !useMurphy8)
                    ? (seqs[i].size()+7)/8
                    : (isProtein && useMurphy8) ? (seqs[i].size()+20)/21
                    : (seqs[i].size()+31)/32;
                uint64_t * twoBitCompressed = new uint64_t[twoBitCompressedSize];
                twoBitCompressor(seqs[i], seqs[i].size(), twoBitCompressed, isProtein, useReducedProtein, useMurphy8);

                int newId = idMap[i];
                seqLengths[newId] = seqs[i].size();
                twoBitCompressedSeqs[newId] = twoBitCompressed;
            } });
            std::cerr << "Allocating Mash Device Arrays" << std::endl;
            MashPlacement::mashDeviceArrays.allocateDeviceArrays(twoBitCompressedSeqs, seqLengths, numSequences, params);

            std::cerr << "Sketch Construction in Progress" << std::endl;
            MashPlacement::mashDeviceArrays.sketchConstructionOnGpu(params);

            MashPlacement::kplacementDeviceArrays.allocateDeviceArrays(numSequences, backboneSize);
            MashPlacement::kplacementDeviceArrays.initializeDeviceArrays(t);
            MashPlacement::kplacementDeviceArrays.addQuery(params, MashPlacement::mashDeviceArrays, MashPlacement::matrixReader, MashPlacement::msaDeviceArrays);
            MashPlacement::kplacementDeviceArrays.printTree(names, output_);
        }
        /* Aligned: 4-bit compress, MSA distance, k-closest placement onto backbone. */
        else if (in == "m" && out == "t")
        {
            uint64_t **fourBitCompressedSeqs = new uint64_t *[numSequences];
            uint64_t *seqLengths = new uint64_t[numSequences];
            tbb::parallel_for(tbb::blocked_range<int>(0, numSequences), [&](tbb::blocked_range<int> range)
                              {
            for (int idx_= range.begin(); idx_ < range.end(); ++idx_) {
                uint64_t i = static_cast<uint64_t>(idx_);
                uint64_t fourBitCompressedSize = isProtein ? (seqs[i].size()+7)/8 : (seqs[i].size()+15)/16;
                uint64_t * fourBitCompressed = new uint64_t[fourBitCompressedSize];
                fourBitCompressor(seqs[i], seqs[i].size(), fourBitCompressed, 0, -1, isProtein);

                int newId = idMap[i];
                seqLengths[newId] = seqs[i].size();
                fourBitCompressedSeqs[newId] = fourBitCompressed;
            } });
            MashPlacement::msaDeviceArrays.allocateDeviceArrays(fourBitCompressedSeqs, seqLengths, numSequences, params);
            MashPlacement::kplacementDeviceArrays.allocateDeviceArrays(numSequences, backboneSize);
            MashPlacement::kplacementDeviceArrays.initializeDeviceArrays(t);
            MashPlacement::kplacementDeviceArrays.addQuery(params, MashPlacement::mashDeviceArrays, MashPlacement::matrixReader, MashPlacement::msaDeviceArrays);
            MashPlacement::kplacementDeviceArrays.printTree(names, output_);
        }
        else
        {
            std::cerr << "Adding new sequnces only supported with input aligned and unaligned sequences\n";
            exit(1);
        }
        return 0;
    }

    /* Aligned FASTA -> Newick. */
    if (in == "m" && out == "t")
    {
        std::vector<std::string> seqs, names_, names;

        readSequences(vm, seqs, names_);
        if (!vm.count("no-trim"))
        {
            double trimGaps = vm["trim-gaps"].as<double>();
            MsaFilter::trimGappyColumns(seqs, trimGaps, isProtein);
        }
        size_t numSequences = seqs.size();
        names.resize(numSequences);
        std::vector<int> ids(numSequences);
        for (int i = 0; i < numSequences; i++)
            ids[i] = i;
        if (!vm.count("no-shuffle"))
        {
            std::mt19937 rnd(time(NULL));
            std::shuffle(ids.begin(), ids.end(), rnd);
        }
        else
        {
            std::cerr << "Disable Random Shuffling." << std::endl;
        }
        /* 4-bit compress aligned sequences. */
        auto compressStart = std::chrono::high_resolution_clock::now();
        // fprintf(stdout, "Compressing input sequence using two-bit encoding.\n");
        uint64_t **fourBitCompressedSeqs = new uint64_t *[numSequences];
        uint64_t *seqLengths = new uint64_t[numSequences];
        tbb::parallel_for(tbb::blocked_range<int>(0, numSequences), [&](tbb::blocked_range<int> range)
                          {
        for (int idx_= range.begin(); idx_ < range.end(); ++idx_) {
            uint64_t i = static_cast<uint64_t>(idx_);
            uint64_t fourBitCompressedSize = isProtein ? (seqs[i].size()+7)/8 : (seqs[i].size()+15)/16;
            uint64_t * fourBitCompressed = new uint64_t[fourBitCompressedSize];
            fourBitCompressor(seqs[i], seqs[i].size(), fourBitCompressed, 0, -1, isProtein);

            seqLengths[ids[i]] = seqs[i].size();
            fourBitCompressedSeqs[ids[i]] = fourBitCompressed;
            names[ids[i]] = names_[i];
        } });

        auto compressEnd = std::chrono::high_resolution_clock::now();
        std::chrono::nanoseconds compressTime = compressEnd - compressStart;
        // std::cout << "Compressed in: " <<  compressTime.count() << " ns\n";
        auto inputEnd = std::chrono::high_resolution_clock::now();
        std::chrono::nanoseconds inputTime = inputEnd - inputStart;
        std::cerr << "Input in: " << inputTime.count() / 1000000 << " ms\n";

        /* Allocate MSA; then placement, k-closest, DC, or conventional NJ. */
        auto createArrayStart = std::chrono::high_resolution_clock::now();
        // fprintf(stdout, "\nAllocating Gpu device arrays.\n");
        // std::cerr<<"########\n";
        // std::cerr<<"########\n";
        MashPlacement::msaDeviceArrays.allocateDeviceArrays(fourBitCompressedSeqs, seqLengths, numSequences, params);
        if (algo == "1" || algo == "0" && numSequences >= placement_thr && numSequences < dc_thr)
        {
            std::cerr << "Using ";
            if (placemode == "-1")
            {
                /* Exact placement: consider all branches. */
                std::cerr << " exact placement mode\n";
                MashPlacement::placementDeviceArrays.allocateDeviceArrays(numSequences);
                auto createArrayEnd = std::chrono::high_resolution_clock::now();
                std::chrono::nanoseconds createArrayTime = createArrayEnd - createArrayStart;
                std::cerr << "Allocated in: " << createArrayTime.count() / 1000000 << " ms\n";

                // Build Tree on Gpu
                auto createTreeStart = std::chrono::high_resolution_clock::now();
                MashPlacement::placementDeviceArrays.findPlacementTree(params, MashPlacement::mashDeviceArrays, MashPlacement::matrixReader, MashPlacement::msaDeviceArrays);
                auto createTreeEnd = std::chrono::high_resolution_clock::now();
                std::chrono::nanoseconds createTreeTime = createTreeEnd - createTreeStart;
                MashPlacement::placementDeviceArrays.printTree(names, output_);
                std::cerr << "Tree Created in: " << createTreeTime.count() / 1000000 << " ms\n";

                // Print first 10 hash values corresponding to each sequence
                // MashPlacement::mashDeviceArrays.printSketchValues(10);
                MashPlacement::msaDeviceArrays.deallocateDeviceArrays();
                MashPlacement::placementDeviceArrays.deallocateDeviceArrays();
            }
            else
            {
                /* K-closest placement. */
                std::cerr << "k-closest placement mode\n";
                MashPlacement::kplacementDeviceArrays.allocateDeviceArrays(numSequences);
                auto createArrayEnd = std::chrono::high_resolution_clock::now();
                std::chrono::nanoseconds createArrayTime = createArrayEnd - createArrayStart;
                std::cerr << "Allocated in: " << createArrayTime.count() / 1000000 << " ms\n";

                // Build Tree on Gpu
                auto createTreeStart = std::chrono::high_resolution_clock::now();
                MashPlacement::kplacementDeviceArrays.findPlacementTree(params, MashPlacement::mashDeviceArrays, MashPlacement::matrixReader, MashPlacement::msaDeviceArrays);
                auto createTreeEnd = std::chrono::high_resolution_clock::now();
                std::chrono::nanoseconds createTreeTime = createTreeEnd - createTreeStart;
                MashPlacement::kplacementDeviceArrays.printTree(names, output_);
                std::cerr << "Tree Created in: " << createTreeTime.count() / 1000000 << " ms\n";

                // Print first 10 hash values corresponding to each sequence
                // MashPlacement::mashDeviceArrays.printSketchValues(10);
                MashPlacement::msaDeviceArrays.deallocateDeviceArrays();
                MashPlacement::kplacementDeviceArrays.deallocateDeviceArrays();
            }
        }
        else if (algo == "3" || algo == "0" && numSequences >= dc_thr)
        {
            /* Divide-and-conquer: backbone, clusters, per-cluster trees. */
            std::cerr<<"Using divide-and-conquer mode\n";
            
            int totalNumSequences = numSequences;
            int backboneSize = numSequences/20;
            params.batchSize = backboneSize;
            params.backboneSize = backboneSize;
            MashPlacement::msaDeviceArraysDC.allocateDeviceArraysDC(fourBitCompressedSeqs, seqLengths, numSequences, params);
            MashPlacement::kplacementDeviceArraysDC.allocateDeviceArraysDC(backboneSize, totalNumSequences);
            auto createArrayEnd = std::chrono::high_resolution_clock::now();
            std::chrono::nanoseconds createArrayTime = createArrayEnd - createArrayStart;
            std::cerr << "Allocated in: " <<  createArrayTime.count()/1000000 << " ms\n";

            //Build Tree on Gpu
            auto createTreeStart = std::chrono::high_resolution_clock::now();
            MashPlacement::kplacementDeviceArraysDC.findBackboneTreeDC(params, MashPlacement::mashDeviceArraysDC, MashPlacement::matrixReader, MashPlacement::msaDeviceArraysDC, MashPlacement::kplacementDeviceArraysHostDC);
            MashPlacement::kplacementDeviceArraysDC.findClustersDC(params, MashPlacement::mashDeviceArraysDC, MashPlacement::matrixReader, MashPlacement::msaDeviceArraysDC, MashPlacement::kplacementDeviceArraysHostDC);
            MashPlacement::kplacementDeviceArraysDC.findClusterTreeDC(params, MashPlacement::mashDeviceArraysDC, MashPlacement::matrixReader, MashPlacement::msaDeviceArraysDC, MashPlacement::kplacementDeviceArraysHostDC);

            auto createTreeEnd = std::chrono::high_resolution_clock::now();
            std::chrono::nanoseconds createTreeTime = createTreeEnd - createTreeStart;
            MashPlacement::kplacementDeviceArraysDC.printTreeDC(names, output_);
            std::cerr << "Tree Created in: " <<  createTreeTime.count()/1000000 << " ms\n";

            // Print first 10 hash values corresponding to each sequence
            // MashPlacement::mashDeviceArrays.printSketchValues(10);
            MashPlacement::msaDeviceArraysDC.deallocateDeviceArraysDC();
            MashPlacement::kplacementDeviceArraysDC.deallocateDeviceArraysDC();
        }
        else
        {
            std::cerr << "Using conventional NJ\n";
            if (numSequences >= 40000)
            {
                std::cerr << "Warning: forcing conventional NJ on large datasets might result in unexpected behavior\n";
            }
            MashPlacement::njDeviceArrays.getDismatrix(
                numSequences, params, MashPlacement::mashDeviceArrays, MashPlacement::matrixReader, MashPlacement::msaDeviceArrays);
            MashPlacement::njDeviceArrays.findNeighbourJoiningTree(names, output_);
            MashPlacement::msaDeviceArrays.deallocateDeviceArrays();
            MashPlacement::njDeviceArrays.deallocateDeviceArrays();
        }
    }
    /* Unaligned FASTA -> Newick. */
    else if (in == "r" && out == "t")
    {
        std::vector<std::string> seqs, names_, names;

        readSequences(vm, seqs, names_);
        size_t numSequences = seqs.size();
        names.resize(numSequences);
        std::vector<int> ids(numSequences);
        for (int i = 0; i < numSequences; i++)
            ids[i] = i;
        if (!vm.count("no-shuffle"))
        {
            std::mt19937 rnd(time(NULL));
            std::shuffle(ids.begin(), ids.end(), rnd);
        }
        else
        {
            std::cerr << "Disable Random Shuffling." << std::endl;
        }

        /* 2-bit compress unaligned sequences for MASH. */
        auto compressStart = std::chrono::high_resolution_clock::now();
        uint64_t **twoBitCompressedSeqs = new uint64_t *[numSequences];
        uint64_t *seqLengths = new uint64_t[numSequences];
        tbb::parallel_for(tbb::blocked_range<int>(0, numSequences), [&](tbb::blocked_range<int> range)
                          {
        for (int idx_= range.begin(); idx_ < range.end(); ++idx_) {
            uint64_t i = static_cast<uint64_t>(idx_);
            uint64_t twoBitCompressedSize = (isProtein && !useReducedProtein && !useMurphy8)
                ? (seqs[i].size()+7)/8
                : (isProtein && useMurphy8) ? (seqs[i].size()+20)/21
                : (seqs[i].size()+31)/32;
            uint64_t * twoBitCompressed = new uint64_t[twoBitCompressedSize];
            twoBitCompressor(seqs[i], seqs[i].size(), twoBitCompressed, isProtein, useReducedProtein, useMurphy8);

            seqLengths[ids[i]] = seqs[i].size();
            twoBitCompressedSeqs[ids[i]] = twoBitCompressed;
            names[ids[i]] = names_[i];
        } });

        auto compressEnd = std::chrono::high_resolution_clock::now();
        std::chrono::nanoseconds compressTime = compressEnd - compressStart;
        // std::cout << "Compressed in: " <<  compressTime.count() << " ns\n";
        auto inputEnd = std::chrono::high_resolution_clock::now();
        std::chrono::nanoseconds inputTime = inputEnd - inputStart;
        std::cerr << "Input in: " << inputTime.count() / 1000000 << " ms\n";

        /* Placement (exact/k-closest), DC, or conventional NJ. */
        if (algo == "1" || algo == "0" && numSequences >= placement_thr && numSequences < dc_thr)
        {
            auto createArrayStart = std::chrono::high_resolution_clock::now();
            // fprintf(stdout, "\nAllocating Gpu device arrays.\n");
            MashPlacement::mashDeviceArrays.allocateDeviceArrays(twoBitCompressedSeqs, seqLengths, numSequences, params);
            auto createArrayEnd = std::chrono::high_resolution_clock::now();
            std::chrono::nanoseconds createArrayTime = createArrayEnd - createArrayStart;
            std::cerr << "Allocated in: " << createArrayTime.count() / 1000000 << " ms\n";

            // Build sketch on Gpu
            auto createSketchStart = std::chrono::high_resolution_clock::now();
            MashPlacement::mashDeviceArrays.sketchConstructionOnGpu(params);
            auto createSketchEnd = std::chrono::high_resolution_clock::now();
            std::chrono::nanoseconds createSketchTime = createSketchEnd - createSketchStart;
            std::cerr << "Sketch Created in: " << createSketchTime.count() / 1000000 << " ms\n";
            if (placemode == "-1")
            {
                std::cerr << "Using exact placement mode\n";
                MashPlacement::placementDeviceArrays.allocateDeviceArrays(numSequences);
                auto createTreeStart = std::chrono::high_resolution_clock::now();
                MashPlacement::placementDeviceArrays.findPlacementTree(params, MashPlacement::mashDeviceArrays, MashPlacement::matrixReader, MashPlacement::msaDeviceArrays);
                auto createTreeEnd = std::chrono::high_resolution_clock::now();
                std::chrono::nanoseconds createTreeTime = createTreeEnd - createTreeStart;
                MashPlacement::placementDeviceArrays.printTree(names, output_);
                std::cerr << "Tree Created in: " << createTreeTime.count() / 1000000 << " ms\n";
                MashPlacement::mashDeviceArrays.deallocateDeviceArrays();
                MashPlacement::placementDeviceArrays.deallocateDeviceArrays();
            }
            else
            {
                std::cerr << "Using k-closest placement mode\n";
                MashPlacement::kplacementDeviceArrays.allocateDeviceArrays(numSequences);
                auto createTreeStart = std::chrono::high_resolution_clock::now();
                MashPlacement::kplacementDeviceArrays.findPlacementTree(params, MashPlacement::mashDeviceArrays, MashPlacement::matrixReader, MashPlacement::msaDeviceArrays);
                auto createTreeEnd = std::chrono::high_resolution_clock::now();
                std::chrono::nanoseconds createTreeTime = createTreeEnd - createTreeStart;
                MashPlacement::kplacementDeviceArrays.printTree(names, output_);
                std::cerr << "Tree Created in: " << createTreeTime.count() / 1000000 << " ms\n";
                MashPlacement::mashDeviceArrays.deallocateDeviceArrays();
                MashPlacement::kplacementDeviceArrays.deallocateDeviceArrays();
            }
        }
        else if (algo == "3" || algo == "0" && numSequences >= dc_thr)
        {
            /* Divide-and-conquer. */
            std::cerr << "Using divide-and-conquer mode\n";

            
            int totalNumSequences = numSequences;
            int backboneSize = numSequences / 100;
            if (numSequences < 40000)
                backboneSize = numSequences / 4;
            params.batchSize = backboneSize;
            params.backboneSize = backboneSize;

            auto createArrayStart = std::chrono::high_resolution_clock::now();
            MashPlacement::mashDeviceArraysDC.allocateDeviceArraysDC(twoBitCompressedSeqs, seqLengths, numSequences, params);
            auto createArrayEnd = std::chrono::high_resolution_clock::now();
            std::chrono::nanoseconds createArrayTime = createArrayEnd - createArrayStart;
            std::cerr << "Allocated in: " << createArrayTime.count() / 1000000 << " ms\n";

            auto createSketchStart = std::chrono::high_resolution_clock::now();
            MashPlacement::mashDeviceArraysDC.sketchConstructionOnGpuDC(params, twoBitCompressedSeqs, seqLengths, numSequences);
            auto createSketchEnd = std::chrono::high_resolution_clock::now();
            std::chrono::nanoseconds createSketchTime = createSketchEnd - createSketchStart;
            std::cerr << "Sketch Created in: " << createSketchTime.count() / 1000000 << " ms\n";

            MashPlacement::kplacementDeviceArraysDC.allocateDeviceArraysDC(backboneSize, totalNumSequences);
            MashPlacement::kplacementDeviceArraysHostDC.allocateHostArraysDC(backboneSize, totalNumSequences);
            auto createTreeStart = std::chrono::high_resolution_clock::now();

            MashPlacement::kplacementDeviceArraysDC.findBackboneTreeDC(params, MashPlacement::mashDeviceArraysDC, MashPlacement::matrixReader, MashPlacement::msaDeviceArraysDC, MashPlacement::kplacementDeviceArraysHostDC);
            MashPlacement::kplacementDeviceArraysDC.findClustersDC(params, MashPlacement::mashDeviceArraysDC, MashPlacement::matrixReader, MashPlacement::msaDeviceArraysDC, MashPlacement::kplacementDeviceArraysHostDC);
            auto createTreeEnd = std::chrono::high_resolution_clock::now();
            std::chrono::nanoseconds createTreeTime = createTreeEnd - createTreeStart;

            MashPlacement::kplacementDeviceArraysDC.findClusterTreeDC(params, MashPlacement::mashDeviceArraysDC, MashPlacement::matrixReader, MashPlacement::msaDeviceArraysDC, MashPlacement::kplacementDeviceArraysHostDC);
            MashPlacement::kplacementDeviceArraysDC.printTreeDC(names, output_);
            MashPlacement::kplacementDeviceArraysDC.deallocateDeviceArraysDC();
            MashPlacement::mashDeviceArraysDC.deallocateDeviceArraysDC();
            std::cerr << "Tree Created in: " << createTreeTime.count() / 1000000 << " ms\n";
            
        }
        else
        {
            /* Conventional NJ. */
            std::cerr << "Using conventional NJ\n";
            if (numSequences >= 40000)
            {
                std::cerr << "Warning: forcing conventional NJ on large datasets might result in unexpected behavior\n";
            }
            auto createArrayStart = std::chrono::high_resolution_clock::now();
            MashPlacement::mashDeviceArrays.allocateDeviceArrays(twoBitCompressedSeqs, seqLengths, numSequences, params);
            auto createArrayEnd = std::chrono::high_resolution_clock::now();
            std::chrono::nanoseconds createArrayTime = createArrayEnd - createArrayStart;
            std::cerr << "Allocated in: " << createArrayTime.count() / 1000000 << " ms\n";

            // Build sketch on Gpu
            auto createSketchStart = std::chrono::high_resolution_clock::now();
            MashPlacement::mashDeviceArrays.sketchConstructionOnGpu(params);
            auto createSketchEnd = std::chrono::high_resolution_clock::now();
            std::chrono::nanoseconds createSketchTime = createSketchEnd - createSketchStart;
            std::cerr << "Sketch Created in: " << createSketchTime.count() / 1000000 << " ms\n";

            auto getDismatrixStart = std::chrono::high_resolution_clock::now();
            MashPlacement::njDeviceArrays.getDismatrix(
                numSequences, params, MashPlacement::mashDeviceArrays, MashPlacement::matrixReader, MashPlacement::msaDeviceArrays);
            auto getDismatrixEnd = std::chrono::high_resolution_clock::now();
            std::chrono::nanoseconds getDismatrixTime = getDismatrixEnd - getDismatrixStart;
            std::cerr << "Distance Matrix Computed in: " << getDismatrixTime.count() / 1000000 << " ms\n";

            auto treeStart = std::chrono::high_resolution_clock::now();
            MashPlacement::njDeviceArrays.findNeighbourJoiningTree(names, output_);
            auto treeEnd = std::chrono::high_resolution_clock::now();
            std::chrono::nanoseconds treeTime = treeEnd - treeStart;
            std::cerr << "Tree Created in: " << treeTime.count() / 1000000 << " ms\n";

            MashPlacement::mashDeviceArrays.deallocateDeviceArrays();
            MashPlacement::njDeviceArrays.deallocateDeviceArrays();
            std::cerr << "Deallocated Arrays\n";
        }

        // Print first 10 hash values corresponding to each sequence
        // MashPlacement::mashDeviceArrays.printSketchValues(10);
    }
    /* PHYLIP distance matrix -> Newick (placement or NJ; no DC). */
    else if (in == "d" && out == "t")
    {
        std::string fileName = vm["input-file"].as<std::string>();
        FILE *filePtr = fopen(fileName.c_str(), "r");
        if (filePtr == nullptr)
        {
            std::cerr << "Cannot open file: " << fileName << std::endl;
            return 1;
        }
        const size_t bufferSize = 64 * 1024 * 1024;
        char *buffer = new char[bufferSize];
        if (setvbuf(filePtr, buffer, _IOFBF, bufferSize) != 0)
        {
            std::cerr << "Failed in setting buffer" << std::endl;
            delete[] buffer;
            fclose(filePtr);
            return 1;
        }
        char *temp = new char[20];
        int numSequences;
        fscanf(filePtr, "%d", &numSequences);
        fgets(temp, 20, filePtr);
        MashPlacement::matrixReader.allocateDeviceArrays(numSequences, filePtr);
        /* Matrix input: placement (exact/k-closest) or NJ only; no DC. */
        if (algo == "1" || algo == "0" && numSequences >= placement_thr && numSequences < dc_thr)
        {
            if (placemode == "-1")
            {
                std::cerr << "Using exact placement mode\n";
                MashPlacement::placementDeviceArrays.allocateDeviceArrays(numSequences);
                MashPlacement::placementDeviceArrays.findPlacementTree(params, MashPlacement::mashDeviceArrays, MashPlacement::matrixReader, MashPlacement::msaDeviceArrays);
                MashPlacement::placementDeviceArrays.printTree(MashPlacement::matrixReader.name, output_);
            }
            else
            {
                std::cerr << "Using k-closest placement mode\n";
                MashPlacement::kplacementDeviceArrays.allocateDeviceArrays(numSequences);
                MashPlacement::kplacementDeviceArrays.findPlacementTree(params, MashPlacement::mashDeviceArrays, MashPlacement::matrixReader, MashPlacement::msaDeviceArrays);
                MashPlacement::kplacementDeviceArrays.printTree(MashPlacement::matrixReader.name, output_);
            }
        }
        else if (algo == "3" || algo == "0" && numSequences >= dc_thr)
        {
            std::cerr << "Divide-and-conquer mode not supported with input matrix\n";
            exit(1);
        }
        else
        {
            std::cerr << "Using conventional NJ\n";
            if (numSequences >= 40000)
            {
                std::cerr << "Warning: forcing conventional NJ on large datasets might result in unexpected behavior\n";
            }
            MashPlacement::njDeviceArrays.getDismatrix(
                numSequences, params, MashPlacement::mashDeviceArrays, MashPlacement::matrixReader, MashPlacement::msaDeviceArrays);
            MashPlacement::njDeviceArrays.findNeighbourJoiningTree(MashPlacement::matrixReader.name, output_);
            MashPlacement::njDeviceArrays.deallocateDeviceArrays();
        }
        fclose(filePtr);
    }
    else
    {
        printf("Invalid input-output combinations!!!!!\n");
        exit(1);
    }
    auto mainEnd = std::chrono::high_resolution_clock::now();
    std::chrono::nanoseconds mainTime = mainEnd - inputStart;
    std::cout << "Total Execution in " << std::fixed <<  static_cast<float>(mainTime.count()) / 1000000000.0 << " s\n";

    return 0;
}
