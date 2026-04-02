#include "PulsarAligner.hpp"
#include "CudaWorker.cuh"
#include <fstream>
#include <thread>
#include <iostream>
#include <algorithm>
#include <cstdlib>

const std::string P_RESET = "\033[0m";
const std::string P_CYAN = "\033[36m";
const std::string P_BLUE = "\033[34m";
const std::string P_MAGENTA = "\033[35m";
const std::string P_GREEN = "\033[32m";

PulsarAligner::PulsarAligner(const std::string& outputBam, const std::string& refFasta) {
    outputBamPath = outputBam;
    loadReference(refFasta);
    
    bamOutput = sam_open(outputBam.c_str(), "wb");
    bamHeader = sam_hdr_init();
    
    sam_hdr_add_line(bamHeader, "HD", "VN", "1.6", "SO", "unsorted", NULL);
    sam_hdr_add_line(bamHeader, "SQ", "SN", refName.c_str(), "LN", std::to_string(refSequence.length()).c_str(), NULL);
    sam_hdr_write(bamOutput, bamHeader);
}

PulsarAligner::~PulsarAligner() {
    bam_hdr_destroy(bamHeader);
    sam_close(bamOutput);

    std::cout << P_CYAN << "\n[POST-PROCESS] " << P_RESET << "BAM file saved. Now launching system Auto-Sort and .bai Indexing...\n";
    std::string cmd = "samtools sort " + outputBamPath + " -o output_sorted.bam && samtools index output_sorted.bam";
    int ret = std::system(cmd.c_str());
    if(ret == 0) {
        std::cout << P_GREEN << "[SUCCESS] " << P_RESET << "output_sorted.bam and output_sorted.bam.bai perfectly generated!\n";
    }
}

void PulsarAligner::loadReference(const std::string& fastaPath) {
    std::ifstream file(fastaPath);
    if (!file.is_open()) {
        refName = "chr1";
        refSequence = "ACGTACGTACGT";
        return;
    }
    
    std::string line;
    std::getline(file, line);
    if (!line.empty() && line[0] == '>') {
        refName = line.substr(1);
        size_t space = refName.find(' ');
        if (space != std::string::npos) refName = refName.substr(0, space);
    } else {
        refName = "chr1";
    }
    
    refSequence = "";
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '>') break;
        refSequence += line;
    }
    std::cout << P_CYAN << "[PRODUCER] " << P_RESET << "Reference genome loaded. Length: " << refSequence.length() << " bases.\n";
}

void PulsarAligner::producer(const std::string& fq1, const std::string& fq2) {
    std::cout << P_CYAN << "[PRODUCER] " << P_RESET << "Reading Paired-End FASTQ records synchronously...\n";

    std::ifstream file1(fq1);
    std::ifstream file2(fq2);
    std::string l1, l2, l3, l4;
    std::string r1, r2, r3, r4;

    while (std::getline(file1, l1) && std::getline(file1, l2) && std::getline(file1, l3) && std::getline(file1, l4) &&
           std::getline(file2, r1) && std::getline(file2, r2) && std::getline(file2, r3) && std::getline(file2, r4)) {
        
        PairedFastqRecord rec;
        rec.name = l1.substr(1);
        size_t space = rec.name.find(' ');
        if (space != std::string::npos) rec.name = rec.name.substr(0, space);
        
        rec.seq1 = l2; rec.qual1 = l4;
        rec.seq2 = r2; rec.qual2 = r4;
        
        std::lock_guard<std::mutex> lock(queueMutex);
        readQueue.push(rec);
        cv.notify_one();
    }
    
    {
        std::lock_guard<std::mutex> lock(queueMutex);
        producerFinished = true;
    }
    cv.notify_all();
}

void PulsarAligner::consumerAndWriter() {
    std::cout << P_CYAN << "[CONSUMER] " << P_RESET << "WFA2-lib alignment engine booted for PAIRED-END mapping. Waiting for data...\n";

    CudaWorker gpuWorker;
    wavefront_aligner_attr_t attributes = wavefront_aligner_attr_default;
    attributes.distance_metric = gap_affine;
    attributes.affine_penalties.match = 0;
    attributes.affine_penalties.mismatch = 4;
    attributes.affine_penalties.gap_opening = 6;
    attributes.affine_penalties.gap_extension = 2;
    attributes.alignment_scope = compute_alignment;
    wavefront_aligner_t* const wf_aligner = wavefront_aligner_new(&attributes);

    int processed_count = 0;

    auto alignRead = [&](const std::string& seq) {
        int pos = -1;
        std::string cigar = "*";
        if (seq.length() >= 15 && refSequence.length() >= seq.length()) {
            std::string seed = seq.substr(0, 15);
            size_t found = refSequence.find(seed);
            if (found != std::string::npos) {
                int ref_start = found;
                int ref_len = std::min(seq.length() * 2, refSequence.length() - ref_start);
                wavefront_align(wf_aligner, refSequence.c_str() + ref_start, ref_len, seq.c_str(), seq.length());
                if (wf_aligner->cigar->begin_offset < wf_aligner->cigar->end_offset) {
                    pos = ref_start;
                    std::string c_str = "";
                    char last_op = wf_aligner->cigar->operations[wf_aligner->cigar->begin_offset];
                    if (last_op == 'X') last_op = 'M';
                    int count = 0;
                    for (int i = wf_aligner->cigar->begin_offset; i < wf_aligner->cigar->end_offset; ++i) {
                        char op = wf_aligner->cigar->operations[i];
                        if (op == 'X') op = 'M';
                        if (op == last_op) { count++; } else {
                            c_str += std::to_string(count) + last_op;
                            last_op = op; count = 1;
                        }
                    }
                    c_str += std::to_string(count) + last_op;
                    cigar = c_str;
                }
            }
        }
        return std::make_pair(pos, cigar);
    };

    while (true) {
        std::unique_lock<std::mutex> lock(queueMutex);
        cv.wait(lock, [this] { return !readQueue.empty() || producerFinished; });
        
        if (readQueue.empty() && producerFinished) break;

        PairedFastqRecord read = std::move(readQueue.front());
        readQueue.pop();
        lock.unlock();

        processed_count++;
        
        auto mapped1 = alignRead(read.seq1);
        auto mapped2 = alignRead(read.seq2);
        
        int pos1 = mapped1.first;
        int pos2 = mapped2.first;
        std::string cigar1 = mapped1.second;
        std::string cigar2 = mapped2.second;

        int flag1 = 4; int flag2 = 4;
        int tlen = 0;
        int mapq1 = 0; int mapq2 = 0;

        if (pos1 >= 0 && pos2 >= 0) {
            flag1 = 99;  
            flag2 = 147; 
            tlen = (pos2 + read.seq2.length()) - pos1;
            mapq1 = 60; mapq2 = 60;
        } else if (pos1 >= 0) {
            flag1 = 73; flag2 = 133; mapq1 = 60;
            pos2 = pos1; 
        } else if (pos2 >= 0) {
            flag1 = 69; flag2 = 153; mapq2 = 60;
            pos1 = pos2; 
        }

        auto writeBamLine = [&](int flag, int pos, int mpos, int ptlen, int mapq, const std::string& cig, const std::string& seq, const std::string& qual) {
            std::string rname = (pos >= 0 || mpos >= 0) ? refName : "*";
            std::string rnext = "=";
            if (pos < 0 && mpos < 0) { rname = "*"; rnext = "*"; }

            std::string sam_line = read.name + "\t" + std::to_string(flag) + "\t" + 
                                   rname + "\t" + 
                                   (pos >= 0 ? std::to_string(pos + 1) : "0") + "\t" + 
                                   std::to_string(mapq) + "\t" + cig + "\t" + rnext + "\t" + 
                                   (mpos >= 0 ? std::to_string(mpos + 1) : "0") + "\t" + 
                                   std::to_string(ptlen) + "\t" + 
                                   seq + "\t" + qual;

            kstring_t str = {0, 0, NULL};
            kputs(sam_line.c_str(), &str);
            bam1_t* bamRecord = bam_init1();
            if (sam_parse1(&str, bamHeader, bamRecord) >= 0) {
                sam_write1(bamOutput, bamHeader, bamRecord);
            }
            bam_destroy1(bamRecord);
            free(str.s);
        };

        writeBamLine(flag1, pos1, pos2, tlen, mapq1, cigar1, read.seq1, read.qual1);
        writeBamLine(flag2, pos2, pos1, -tlen, mapq2, cigar2, read.seq2, read.qual2);
    }
    
    std::cout << P_CYAN << "[CONSUMER] " << P_RESET << "All Paired-End processing finished! Finalizing output.\n";
    wavefront_aligner_delete(wf_aligner);
}

void PulsarAligner::runPipeline(const std::string& fq1, const std::string& fq2) {
    std::thread prod(&PulsarAligner::producer, this, fq1, fq2);
    std::thread cons(&PulsarAligner::consumerAndWriter, this);

    prod.join();
    cons.join();
}
