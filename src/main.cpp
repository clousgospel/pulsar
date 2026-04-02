#include "PulsarAligner.hpp"
#include <iostream>
#include <filesystem>

const std::string C_RESET = "\033[0m";
const std::string C_CYAN = "\033[36m";
const std::string C_GREEN = "\033[32m";
const std::string C_MAGENTA = "\033[35m";
const std::string C_YELLOW = "\033[33m";

int main(int argc, char** argv) {
    std::cout << "\n" << C_CYAN << "=========================================================" << C_RESET << "\n";
    std::cout << C_GREEN << "PULSAR: Parallel Ultra-Learned Spliced Alignment Resource\n" << C_RESET;
    std::cout << C_MAGENTA << "github.com/clousgospel\n" << C_RESET;
    std::cout << C_CYAN << "=========================================================" << C_RESET << "\n\n";

    if (argc < 4) {
        std::cerr << C_MAGENTA << "Usage:   " << C_RESET << "./pulsar <Read1.fastq> <Read2.fastq> <Reference.fasta> [Output.bam]\n";
        std::cerr << C_MAGENTA << "Example: " << C_RESET << "./pulsar patient_1.fq patient_2.fq hg38.fa patient_aligned.bam\n\n";
        return 1;
    }

    std::string fq1 = argv[1];
    std::string fq2 = argv[2];
    std::string refFasta = argv[3];
    std::string outputBam = (argc > 4) ? argv[4] : "output.bam";

    if (!std::filesystem::exists(fq1) || !std::filesystem::exists(fq2)) {
        std::cerr << "\n[ERROR] FASTQ pairs not found. Please check your data pathways:\n  -> " << fq1 << "\n  -> " << fq2 << "\n\n";
        return 1;
    }
    if (!std::filesystem::exists(refFasta)) {
        std::cerr << "\n[ERROR] Reference FASTA genome not found: " << refFasta << "\n\n";
        return 1;
    }

    std::cout << C_YELLOW << "[SYSTEM] " << C_RESET << "Initializing Hybrid CPU & GPU Paired-End Aligner...\n";
    std::cout << C_YELLOW << "[STAGE 1] " << C_RESET << "Loading Reference Genome from: " << refFasta << "\n";

    {
        PulsarAligner aligner(outputBam, refFasta);
        
        std::cout << C_YELLOW << "[STAGE 2] " << C_RESET << "Starting Paired-End Pipeline on:\n"
                  << "   -> " << fq1 << "\n   -> " << fq2 << "\n";
        aligner.runPipeline(fq1, fq2);
    }
    
    std::cout << "\n" << C_GREEN << "[SUCCESS] " << C_RESET << "All processing pipelines executed perfectly. Output is ready.\n\n";
    return 0;
}
