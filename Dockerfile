# BILBO: Dynamic Manipulation of Deformable Objects using Imitation Learning with
# Adaptation to Hardware Constraints (IROS 2024). Offline parts, without robots:
#   1. the authors' plot_runs_final.py on the recorded runs, against Fig. 5-8;
#   2. tau-DMP, TC-DMP and Opt-DMP on the human demonstration, in GNU Octave.
#
# Build: docker build -t bilbo-bag:demo .
# Run:   docker run --rm bilbo-bag:demo
# Keep the outputs: add  -v "$PWD/out:/out" -e OUT_DIR=/out  (folder writable for uid 1000)
# Part 1 only: add  runs  at the end of the run command; one bag only:  dmp A
FROM gnuoctave/octave:9.4.0

RUN apt-get -o Acquire::Retries=5 update \
 && DEBIAN_FRONTEND=noninteractive apt-get -o Acquire::Retries=5 install -y \
      --no-install-recommends cmake python3-matplotlib python3-numpy python3-pandas \
 && rm -rf /var/lib/apt/lists/*

COPY . /opt/bilbo_bag

# OSQP 0.6.2 with its interface, from the sources in the repository
RUN bash /opt/bilbo_bag/docker/build_osqp.sh /opt/bilbo_bag /opt/osqp

RUN id -u 1000 >/dev/null 2>&1 || useradd -m -u 1000 demo
USER 1000
ENV HOME=/tmp MPLCONFIGDIR=/tmp/matplotlib OSQP_DIR=/opt/osqp OMP_NUM_THREADS=2
WORKDIR /tmp
ENTRYPOINT ["python3", "/opt/bilbo_bag/docker/demo/run_demo.py"]
