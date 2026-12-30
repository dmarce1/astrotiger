#!/usr/bin/env bash
# Build the same HPX 2.0.0 release as Octo-Tiger's CPU regression job.
set -euo pipefail

revision=c8a2b59c1100ac975222927b2a85192f406e1ba2
export TMPDIR=/var/tmp
work=$(mktemp -d "$TMPDIR/octoii-hpx.XXXXXXXX")
curl --fail --silent --show-error --location --retry 3 \
    "https://codeload.github.com/TheHPXProject/hpx/tar.gz/$revision" \
    --output "$work/hpx.tar.gz"
tar -xzf "$work/hpx.tar.gz" --strip-components=1 -C "$work"

/usr/bin/cmake -S "$work" -B "$work/build" -G Ninja \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$HOME/.cache/octoii/hpx" \
    -DHPX_WITH_CXX_STANDARD=20 -DHPX_WITH_MALLOC=system \
    -DHPX_WITH_NETWORKING=ON -DHPX_WITH_PARCELPORT_TCP=ON \
    -DHPX_WITH_TESTS=OFF -DHPX_WITH_EXAMPLES=OFF
/usr/bin/cmake --build "$work/build" --target install
