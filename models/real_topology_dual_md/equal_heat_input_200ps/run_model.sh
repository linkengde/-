#!/usr/bin/env bash
set -euo pipefail

# 使用独立虚拟环境运行一个模型，避免覆盖仓库或历史计算环境。
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MODEL="${1:?用法：run_model.sh B|M3_star [目标时间ps] [输出目录] [--resume]}"
TARGET_PS="${2:-200}"
OUTPUT_DIR="${3:-/tmp/ag_b_m3star_equal_source_200ps}"
if (( $# > 0 )); then shift; fi
if (( $# > 0 )); then shift; fi
if (( $# > 0 )); then shift; fi
VENV_DIR="${AG_BM3_VENV:-/tmp/ag-bm3star-equal-source-venv}"

if [[ ! -x "${VENV_DIR}/bin/python" ]]; then
    echo "未找到 Python 环境：${VENV_DIR}。请先按 README 安装 requirements.txt。" >&2
    exit 2
fi

# 优先使用虚拟环境中随 MPICH 提供的运行库，否则使用系统 MPICH 安装。
MPI_LIBRARY="$(find "${VENV_DIR}/lib" -type f -name 'libmpi-*.so.12*' -print -quit)"
if [[ -n "${MPI_LIBRARY}" ]]; then
    MPI_LIBRARY_DIR="$(dirname "${MPI_LIBRARY}")"
    ln -sfn "$(basename "${MPI_LIBRARY}")" "${MPI_LIBRARY_DIR}/libmpi.so.12"
    export LD_LIBRARY_PATH="${MPI_LIBRARY_DIR}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
else
    MPI_FOUND=0
    if ldconfig -p 2>/dev/null | grep -q 'libmpi.so.12'; then
        MPI_FOUND=1
    else
        IFS=':' read -r -a SEARCH_DIRS <<< "${LD_LIBRARY_PATH:-}"
        for SEARCH_DIR in "${SEARCH_DIRS[@]}"; do
            if [[ -e "${SEARCH_DIR}/libmpi.so.12" ]]; then
                MPI_FOUND=1
                break
            fi
        done
    fi
    if (( MPI_FOUND == 0 )); then
        echo "未找到 MPICH 运行库 libmpi.so.12；请安装系统 MPICH 运行库或设置 LD_LIBRARY_PATH。" >&2
        exit 2
    fi
fi
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"

exec "${VENV_DIR}/bin/python" "${SCRIPT_DIR}/run_equal_source_ttm_md.py" \
    --model "${MODEL}" --target-ps "${TARGET_PS}" \
    --output-dir "${OUTPUT_DIR}" "$@"
