#!/bin/sh
# binUnsorted has no RPATH, and this base keeps libstdc++ in /usr/local/lib (bioconda's
# own binaries find it through their RPATH). Point the loader there for this binary
# only: an image-wide LD_LIBRARY_PATH would also apply to the host `aws` CLI that
# AWS Batch mounts into the task for S3 staging.
LD_LIBRARY_PATH=/usr/local/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} exec /usr/local/libexec/binUnsorted "$@"
