# Source in a fresh Bash session. Keep the provider's base environment intact.
export WCM_HOME=${WCM_HOME:-/root/gpufree-data/wcm-phase2}
export CUDA_HOME=${CUDA_HOME:-/usr/local/cuda}
export PATH="$WCM_HOME/env/bin:$WCM_HOME/native/bin:$CUDA_HOME/bin:$PATH"
export LD_LIBRARY_PATH="$WCM_HOME/native/lib:$WCM_HOME/env/lib:$CUDA_HOME/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export CMAKE_PREFIX_PATH="$WCM_HOME/env:$WCM_HOME/native"
export CUDACXX="$CUDA_HOME/bin/nvcc"
export PYTHONNOUSERSITE=1 MPLBACKEND=Agg
unset PYTHONHOME PYTHONPATH
export TMPDIR="$WCM_HOME/tmp" XDG_CACHE_HOME="$WCM_HOME/cache"
export CONDA_PKGS_DIRS="$WCM_HOME/pkgs"
