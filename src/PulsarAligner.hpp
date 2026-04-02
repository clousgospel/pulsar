#pragma once
#include <string>
#include <queue>
#include <mutex>
#include <condition_variable>
#include <filesystem>
#include <vector>

extern "C" {
    #include <htslib/sam.h>
    #include <htslib/hts.h>
    #include <htslib/kstring.h>
}

extern "C" {
    #include <wavefront/wavefront_align.h>
}

struct PairedFastqRecord {
    std::string name;
    std::string seq1;
    std::string qual1;
    std::string seq2;
    std::string qual2;
};

class PulsarAligner {
private:
    std::queue<PairedFastqRecord> readQueue;
    std::mutex queueMutex;
    std::condition_variable cv;
    bool producerFinished = false;
    
    samFile* bamOutput;
    bam_hdr_t* bamHeader;
    
    std::string outputBamPath;

    std::string refSequence;
    std::string refName;

    void loadReference(const std::string& fastaPath);

public:
    PulsarAligner(const std::string& outputBam, const std::string& refFasta);
    ~PulsarAligner();
    
    void runPipeline(const std::string& fq1, const std::string& fq2);
    void producer(const std::string& fq1, const std::string& fq2);
    void consumerAndWriter();
};
