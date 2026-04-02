#pragma once
#include <cstdlib>
#include <memory>
#include <new>

#ifdef _WIN32
#include <malloc.h>
#endif

struct alignas(64) AlignedSequenceData {
  char *sequences;
  int *lengths;
  size_t capacity;

  AlignedSequenceData(size_t size) : capacity(size) {
#ifdef _WIN32
    sequences = static_cast<char *>(_aligned_malloc(size * sizeof(char), 64));
    lengths = static_cast<int *>(_aligned_malloc(size * sizeof(int), 64));
#else
    sequences =
        static_cast<char *>(std::aligned_alloc(64, size * sizeof(char)));
    lengths = static_cast<int *>(std::aligned_alloc(64, size * sizeof(int)));
#endif
  }

  ~AlignedSequenceData() {
#ifdef _WIN32
    _aligned_free(sequences);
    _aligned_free(lengths);
#else
    std::free(sequences);
    std::free(lengths);
#endif
  }
};
