#!/bin/bash
set -e

echo "========================================================="
echo "PULSAR: Dependency Installation Setup"
echo "github.com/clousgospel"
echo "========================================================="

echo -e "\n[1/4] Updating package lists and installing core build tools..."
sudo apt-get update -y
sudo apt-get install -y build-essential cmake git autoconf autogen gcc g++

echo -e "\n[2/4] Installing C++ compression and API libraries for genomics..."
sudo apt-get install -y zlib1g-dev libbz2-dev liblzma-dev libcurl4-gnutls-dev libssl-dev samtools

echo -e "\n[3/4] Fetching and compiling HTSlib (Industry standard SAM/BAM API)..."
if [ ! -d "htslib" ]; then
    git clone --recurse-submodules https://github.com/samtools/htslib.git
fi
cd htslib
autoreconf -i
./configure
make -j4
sudo make install
cd ..

echo -e "\n[4/4] Fetching and compiling WFA2-lib (Wavefront Alignment Engine)..."
if [ ! -d "WFA2-lib" ]; then
    git clone https://github.com/smarco/WFA2-lib.git
fi
cd WFA2-lib
make clean all
sudo cp build/libwfa2.a /usr/local/lib/ || true
sudo cp -r wavefront /usr/local/include/ || true
cd ..

echo -e "\nCleaning up installation files..."
rm -rf htslib WFA2-lib

echo "========================================================="
echo "[SUCCESS] All necessary dependencies are installed!"
echo "You can now build Pulsar using the following commands:"
echo "  mkdir build && cd build && cmake .. && make"
echo "========================================================="
