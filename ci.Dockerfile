FROM docker.io/library/alpine:3.25.0@sha256:c0842bd71f735671dfed8716632d34c9774e108e836aaae37b7109f30ad238e1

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
