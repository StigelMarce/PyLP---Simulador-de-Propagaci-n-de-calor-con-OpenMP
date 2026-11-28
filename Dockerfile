FROM ubuntu:22.04

ARG home_dir=/home
ENV WEB_DOCUMENT_ROOT=$home_dir
WORKDIR $home_dir

ENV TERM=xterm\
    TZ=America/Argentina/Cordoba\
    DEBIAN_FRONTEND=noninteractive

RUN apt-get update -y && apt-get install -y \
    bzip2 \
    cmake \
    g++ \
    gcc \
    git \
    libopenmpi-dev \
    openmpi-bin \
    python3-dev \
    python3-pip \
    vim \
    htop      

COPY backend/src/main.cpp /tmp/simulador_calor.cpp
RUN g++ -O2 -fopenmp /tmp/simulador_calor.cpp -o /usr/local/bin/simulador_calor \
    && rm /tmp/simulador_calor.cpp

# Instalamos las dependencias para nuestra interfaz web
RUN pip3 install streamlit matplotlib pandas numpy pillow streamlit-image-coordinates

ENTRYPOINT ["tail", "-f", "/dev/null"]