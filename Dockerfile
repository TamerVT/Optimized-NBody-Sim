FROM ubuntu:latest

RUN apt-get update && \
    apt-get install -y build-essential \
    clang-19 \
    cmake \
    libsimde-dev \
    git

RUN update-alternatives --install /usr/bin/clang clang /usr/bin/clang-19 100 && \
    update-alternatives --install /usr/bin/clang++ clang++ /usr/bin/clang++-19 100

COPY . /app

# run forever
CMD ["tail", "-f", "/dev/null"]
