FROM docker.io/library/alpine:3.24.4

# Full LLVM toolchain.
RUN apk add --no-cache \
        clang \
        clang-extra-tools \
        compiler-rt \
        curl \
        git \
        lld \
        llvm \
        llvm-libunwind-dev \
        make \
        openmp
