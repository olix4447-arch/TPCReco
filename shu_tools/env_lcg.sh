# env_lcg.sh - environment for the AlmaLinux 9 JupyterLab image, which has no ROOT/Boost of its own
# (sourced, bash). The TPCReco_develAK/build directory was made in the Ubuntu ELITPC image and does not run
# here (GLIBC_2.38, /opt/root), so a separate build made with the LCG stack from CVMFS is used.
#   source env_lcg.sh ; ./00_check.sh ; ./02_run_v2.sh ...
source /cvmfs/sft.cern.ch/lcg/views/LCG_107a/x86_64-el9-gcc14-opt/setup.sh
export TPCRECO_BUILD="${TPCRECO_BUILD:-/home/jovyan/HIgS_analysis/build_lcg}"
