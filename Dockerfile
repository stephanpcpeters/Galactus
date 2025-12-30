FROM ubuntu:16.04

# Build arguments for user mapping
ARG USER_ID=1000
ARG GROUP_ID=1000
ARG USERNAME=stephan

# Prevent interactive prompts during build
ENV DEBIAN_FRONTEND=noninteractive

# Install system dependencies
RUN apt-get update && apt-get install -y \
    python2.7 \
    python-pip \
    python-dev \
    python-numpy \
    python-scipy \
    python-matplotlib \
    python-pyfits \
    cmake \
    g++ \
    libboost-python-dev \
    libboost-all-dev \
    make \
    git \
    && rm -rf /var/lib/apt/lists/*

# Upgrade pip and install Python packages
RUN pip install --upgrade 'pip<21' && \
    pip install emcee==2.2.1 PyUblas

# Set working directory
WORKDIR /galactus

# Copy the entire codebase
COPY . /galactus/

# Build the C++ extensions
RUN cd support/src && \
    rm -rf build && \
    mkdir build && \
    cd build && \
    cmake .. && \
    make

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
