#!/bin/bash
# Build the openEMS GPU plugin for NVIDIA cards (EMSETUP Engine=gpu, spec §8.5) for the installed openEMS.
# Usage: tools/build_gpu_plugin.sh OUT_DIR [ARCH]    ARCH: native (default, the GPU of this machine), all-major, or e.g. 61
#   -> OUT_DIR/openEMS_gpu_hip_nvidia.so. The installed openEMS is not touched. To use the plugin, set
#      OPENEMS_PLUGIN_PATH=OUT_DIR or copy it to <openEMS>/lib/openEMS/plugins/.
# Needs the openEMS source tree of the installed version (OPENEMS_SRC), CMake >= 3.24 and an NVIDIA driver at run time.
# For your own use only: the result contains parts of the CUDA runtime and must not be distributed with openEMS (GPL).
# Downloads ~55 MB to build/gpu: parts of the NVIDIA CUDA Toolkit 12.6 (NVIDIA's licence applies: build/gpu/cuda/LICENSE;
# 12.x because CUDA 13 dropped GTX 10xx and older) and AMD's HIP headers (MIT). No root, nothing installed system-wide.
set -euo pipefail
[ $# -ge 1 ] && [ "${1#-}" = "$1" ] || { sed -n '2,11s/^# \?//p' "$0"; exit 1; }
OUT=$(realpath -m "$1"); ARCH=${2:-native}
cd "$(dirname "$0")/.."
B=$PWD/build/gpu; SRC=${OPENEMS_SRC:-$HOME/opt/src/openEMS-Project}/openEMS; PREFIX=${OPENEMS_PREFIX:-$HOME/opt/openEMS}
CUDA_URL=https://developer.download.nvidia.com/compute/cuda/redist
HIP_URL=https://repo.radeon.com/rocm/apt/6.4.3/pool/main/h/hip-dev/hip-dev_6.4.43484.60403-128~22.04_amd64.deb
PARTS="cuda_nvcc/linux-x86_64/cuda_nvcc-linux-x86_64-12.6.85-archive.tar.xz 840deff234d9bef20d6856439c49881cb4f29423b214f9ecd2fa59b7ac323817
cuda_cudart/linux-x86_64/cuda_cudart-linux-x86_64-12.6.77-archive.tar.xz f74689258a60fd9c5bdfa7679458527a55e22442691ba678dcfaeffbf4391ef9
cuda_cccl/linux-x86_64/cuda_cccl-linux-x86_64-12.6.77-archive.tar.xz 9c3145ef01f73e50c0f5fcf923f0899c847f487c529817daa8f8b1a3ecf20925
cuda_profiler_api/linux-x86_64/cuda_profiler_api-linux-x86_64-12.6.77-archive.tar.xz 0807ec2335ea358a96f984ce08cc0b3d572b5cc486f9082fc3afa9a1773f2a58"
HIP_SHA=b4a90d5bfcd12375989d095f487bf511f4da858d429b4218a56a846155942a16

# a plugin is accepted only by the build of libopenEMS whose id it carries
ID=$(strings "$PREFIX/lib/libopenEMS.so" | sed -nE 's/^v[0-9.]+(-[0-9]+-g[0-9a-f]+)?-([A-Za-z0-9]{12})$/\2/p' | head -1)
[ -n "$ID" ] || { echo "no plugin id in $PREFIX/lib/libopenEMS.so: openEMS older than 0.37, or a release build"; exit 1; }
HAVE=$(git -C "$SRC" describe --tags); strings "$PREFIX/lib/libopenEMS.so" | grep -xF "$HAVE" >/dev/null ||
    { echo "the source tree $SRC ($HAVE) is not the version installed in $PREFIX"; exit 1; }

fetch() { [ -f "$B/dl/$2" ] || curl -fsS -o "$B/dl/$2" "$1"; echo "$3  $B/dl/$2" | sha256sum -c --quiet; }
mkdir -p "$B/dl" "$B/cuda" "$B/hip" "$OUT"
while read -r path sha; do
    f=$(basename "$path"); fetch "$CUDA_URL/$path" "$f" "$sha"; tar -xJf "$B/dl/$f" -C "$B/cuda" --strip-components=1
done <<< "$PARTS"
fetch "$HIP_URL" hip-dev.deb "$HIP_SHA"; dpkg-deb -x "$B/dl/hip-dev.deb" "$B/hip"
ln -sfn lib "$B/cuda/lib64"                      # nvcc looks for lib64, the archives have lib

export PATH=$B/cuda/bin:$PATH
rm -rf "$B/build"
cmake -S "$SRC" -B "$B/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$B/unused" -DCSXCAD_ROOT_DIR="$PREFIX" \
    -DFPARSER_ROOT_DIR="$PREFIX" -DOPENEMS_HIP_AS_CUDA=ON -DHIP_INCLUDE_DIR="$B/hip/opt/rocm-6.4.3/include" \
    -DCMAKE_CUDA_COMPILER="$B/cuda/bin/nvcc" -DCMAKE_CUDA_ARCHITECTURES="$ARCH" -DOPENEMS_GPU_BUILD_ID="$ID" > "$B/build.log" 2>&1 &&
cmake --build "$B/build" -j"$(nproc)" --target openEMS_gpu_hip_nvidia >> "$B/build.log" 2>&1 || { tail -20 "$B/build.log"; echo "see $B/build.log"; exit 1; }
cp "$B/build/plugins/openEMS_gpu_hip_nvidia.so" "$OUT/"
echo "built $OUT/openEMS_gpu_hip_nvidia.so for openEMS $HAVE, architectures: $ARCH"
