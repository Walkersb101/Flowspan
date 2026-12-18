FROM ghcr.io/actions/actions-runner:2.339.0

USER root
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential ccache cmake gcc-14 g++-14 python3-venv \
    libopenmpi-dev openmpi-bin libgl1-mesa-dev libx11-dev libxrandr-dev \
    libxinerama-dev libxcursor-dev libxi-dev \
    && rm -rf /var/lib/apt/lists/* \
    && python3 -m venv /opt/flowspan-ci \
    && /opt/flowspan-ci/bin/pip install --no-cache-dir uv==0.11.23 \
    && rm -f /etc/sudoers.d/runner \
    && gpasswd -d runner sudo \
    && install -d -o runner -g runner /var/cache/flowspan-ccache

ENV PATH="/opt/flowspan-ci/bin:$PATH" \
    CCACHE_DIR=/var/cache/flowspan-ccache \
    CCACHE_MAXSIZE=4G \
    CCACHE_COMPILERCHECK=content \
    CMAKE_C_COMPILER_LAUNCHER=ccache \
    CMAKE_CXX_COMPILER_LAUNCHER=ccache
USER runner
WORKDIR /home/runner
