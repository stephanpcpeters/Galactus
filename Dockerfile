# Galactus Docker Environment - Python 3.11
#
# NOTE: The C++ extensions (integrator2, beam2) require Phase 3 (pybind11 migration)
# to be completed before they will work. Until then, this Dockerfile sets up the
# Python 3.11 environment but the C++ extensions will not build.
#
# For the legacy Python 2.7 environment, see Dockerfile.legacy

FROM python:3.11-slim-bookworm

# Build arguments for user mapping
ARG USER_ID=1000
ARG GROUP_ID=1000
ARG USERNAME=stephan

# Prevent interactive prompts during build
ENV DEBIAN_FRONTEND=noninteractive

# Install system dependencies
RUN apt-get update && apt-get install -y \
    cmake \
    g++ \
    make \
    git \
    libgomp1 \
    && rm -rf /var/lib/apt/lists/*

# Install Python packages
RUN pip install --no-cache-dir \
    numpy>=1.24 \
    scipy>=1.10 \
    matplotlib>=3.7 \
    astropy>=5.0 \
    emcee>=3.0 \
    pybind11>=2.11

# Set working directory
WORKDIR /galactus

# Copy the entire codebase
COPY . /galactus/

# Create results directory
RUN mkdir -p /galactus/results

# Create user matching host user to avoid permission issues
RUN groupadd -g ${GROUP_ID} ${USERNAME} || true && \
    useradd -m -u ${USER_ID} -g ${GROUP_ID} -s /bin/bash ${USERNAME} || true && \
    mkdir -p /home/${USERNAME} && \
    chown -R ${USER_ID}:${GROUP_ID} /home/${USERNAME}

# Set permissions on galactus directory
RUN chown -R ${USER_ID}:${GROUP_ID} /galactus

# Set environment variables
ENV PYTHONPATH=/galactus
ENV OMP_NUM_THREADS=4
ENV HOME=/home/${USERNAME}

# Switch to user
USER ${USERNAME}

# Default command - run bash so user can execute commands
CMD ["/bin/bash"]
