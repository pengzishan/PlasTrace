#!/usr/bin/env bash
set -euo pipefail
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH LD_PRELOAD
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

PF_VERSION='0.1.0'

PF_SOURCE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
PF_PREFIX="${HOME}/.local/share/PlasTrace"
PF_REUSE=0
PF_PLAN=0
PF_MANAGER=''
PF_CHANNEL_BASE=''
PF_PIP_INDEX=''
PF_ARGS=("$@")

for ((i=0; i<${#PF_ARGS[@]}; i++)); do
  case "${PF_ARGS[$i]}" in
    --help|-h)
      printf '%s\n' "PlasTrace $PF_VERSION installer (Linux x86_64)" \
        'Usage: bash install.sh [--prefix PATH] [--database NAME] [--database-prefix PATH]' \
        '       bash install.sh --reuse-config PATH [--prefix PATH]' \
        'Options: --database-archive PATH, --archive-md5 HEX, --manager PATH,' \
        '         --channel-base HTTPS_URL, --pip-index-url HTTPS_URL,' \
        '         --bin-dir PATH, --plan (print installation plan only).' \
        'Fresh installation prepares tool environments and the selected official database.' \
        'The default database is General; existing environments/databases can be reused.' \
        'A channel base supplies both conda-forge and bioconda without changing user configuration.' \
        'This archive includes checked plasmidCC/gplas wheels and installs Python dependencies as wheels.' \
        'Bootstrap and installation diagnostics are saved in PREFIX/logs/install.log.'
      exit 0 ;;
    --prefix) i=$((i+1)); PF_PREFIX="${PF_ARGS[$i]:?Missing --prefix value}" ;;
    --prefix=*) PF_PREFIX="${PF_ARGS[$i]#*=}" ;;
    --reuse-config|--reuse-config=*) PF_REUSE=1 ;;
    --plan) PF_PLAN=1 ;;
    --manager) i=$((i+1)); PF_MANAGER="${PF_ARGS[$i]:?Missing --manager value}" ;;
    --manager=*) PF_MANAGER="${PF_ARGS[$i]#*=}" ;;
    --channel-base) i=$((i+1)); PF_CHANNEL_BASE="${PF_ARGS[$i]:?Missing --channel-base value}" ;;
    --channel-base=*) PF_CHANNEL_BASE="${PF_ARGS[$i]#*=}" ;;
    --pip-index-url) i=$((i+1)); PF_PIP_INDEX="${PF_ARGS[$i]:?Missing --pip-index-url value}" ;;
    --pip-index-url=*) PF_PIP_INDEX="${PF_ARGS[$i]#*=}" ;;
  esac
done

for PF_URL in "$PF_CHANNEL_BASE" "$PF_PIP_INDEX"; do
  if [[ -n "$PF_URL" && ! "$PF_URL" =~ ^https://[^/[:space:]@?#]+(/[^[:space:]@?#]*)?$ ]]; then
    printf '%s\n' 'Package source URLs must use HTTPS and contain no credentials, query or fragment.' >&2
    exit 2
  fi
done

if [[ "$(uname -s)" != Linux || "$(uname -m)" != x86_64 ]]; then
  printf '%s\n' 'This installation package targets Linux x86_64.' >&2
  exit 2
fi

# Existing installations use their present Python/tools; no environment rebuild.
if (( PF_REUSE || PF_PLAN )); then
  PF_PYTHON=$(command -v python3 || command -v python || true)
  [[ -n "$PF_PYTHON" ]] || { printf '%s\n' 'Python 3.10+ is required for reuse/plan mode.' >&2; exit 2; }
  exec "$PF_PYTHON" -I -B -u "$PF_SOURCE/scripts/setup_distribution.py" "${PF_ARGS[@]}"
fi

[[ -f "$PF_SOURCE/resources/wheelhouse/manifest.json" ]] || {
  printf '%s\n' 'Incomplete package: bundled dependency wheel manifest is missing.' >&2; exit 2;
}

command -v realpath >/dev/null || { printf '%s\n' 'The installer needs realpath from coreutils.' >&2; exit 2; }
PF_PREFIX=$(realpath -m -- "$PF_PREFIX")
PF_USER_HOME=$(realpath -m -- "$HOME")
[[ "$PF_PREFIX" != / && "$PF_PREFIX" != "$PF_USER_HOME" && -n "$PF_PREFIX" ]] || exit 2
case "$PF_PREFIX/" in "$PF_SOURCE/"*) printf '%s\n' 'Choose an installation directory outside the source package.' >&2; exit 2;; esac
case "$PF_SOURCE/" in "$PF_PREFIX/"*) printf '%s\n' 'Choose a dedicated installation directory.' >&2; exit 2;; esac
if [[ -d "$PF_PREFIX" && ! -f "$PF_PREFIX/.PlasTrace-installer" ]]; then
  shopt -s nullglob dotglob
  PF_EXISTING=("$PF_PREFIX"/*)
  (( ${#PF_EXISTING[@]} == 0 )) || { printf '%s\n' 'Installation directory contains unrelated files; choose --prefix.' >&2; exit 2; }
fi
if [[ -f "$PF_PREFIX/.PlasTrace-installer" ]]; then
  [[ "$(cat "$PF_PREFIX/.PlasTrace-installer")" == "PlasTrace $PF_VERSION" ]] || exit 2
fi
mkdir -p -- "$PF_PREFIX"
printf '%s\n' "PlasTrace $PF_VERSION" > "$PF_PREFIX/.PlasTrace-installer"
mkdir -p -- "$PF_PREFIX/logs"
PF_INSTALL_LOG="$PF_PREFIX/logs/install.log"
printf '\nPlasTrace %s runtime preparation\nSource: %s\n' "$PF_VERSION" "$PF_SOURCE" >> "$PF_INSTALL_LOG"
printf 'PlasTrace %s installer\nSource: %s\nPreparing installation runtime. Log: %s\n' "$PF_VERSION" "$PF_SOURCE" "$PF_INSTALL_LOG"
printf '%s\n' 'Installation build: install-check-12; automatic network retries and full diagnostics enabled.'

# These same data files are read by the later Python installer. Explicit user
# environment overrides remain local to this installation process.
PF_NETWORK_KEYS=':'
while IFS='=' read -r PF_KEY PF_DEFAULT || [[ -n "$PF_KEY" ]]; do
  [[ -z "$PF_KEY" || "$PF_KEY" == \#* ]] && continue
  case "$PF_KEY" in
    CONDA_REMOTE_CONNECT_TIMEOUT_SECS|CONDA_REMOTE_READ_TIMEOUT_SECS|CONDA_REMOTE_MAX_RETRIES|PIP_DEFAULT_TIMEOUT|PIP_RETRIES|PlasTrace_INSTALL_NETWORK_ATTEMPTS|PlasTrace_INSTALL_NETWORK_RETRY_DELAY) ;;
    *) printf 'Invalid installation network setting: %s\n' "$PF_KEY" >&2; exit 2 ;;
  esac
  [[ "$PF_NETWORK_KEYS" != *":$PF_KEY:"* && "$PF_DEFAULT" =~ ^[0-9]+$ ]] || exit 2
  PF_NETWORK_KEYS+="$PF_KEY:"
  PF_VALUE="${!PF_KEY:-$PF_DEFAULT}"
  [[ "$PF_VALUE" =~ ^[0-9]+$ ]] || { printf 'Invalid installation network value: %s\n' "$PF_KEY" >&2; exit 2; }
  case "$PF_KEY" in
    CONDA_REMOTE_CONNECT_TIMEOUT_SECS|CONDA_REMOTE_READ_TIMEOUT_SECS|PIP_DEFAULT_TIMEOUT|PlasTrace_INSTALL_NETWORK_ATTEMPTS)
      (( 10#$PF_VALUE > 0 )) || exit 2 ;;
  esac
  export "$PF_KEY=$((10#$PF_VALUE))"
done < "$PF_SOURCE/resources/install-network.env"
for PF_KEY in CONDA_REMOTE_CONNECT_TIMEOUT_SECS CONDA_REMOTE_READ_TIMEOUT_SECS CONDA_REMOTE_MAX_RETRIES PIP_DEFAULT_TIMEOUT PIP_RETRIES PlasTrace_INSTALL_NETWORK_ATTEMPTS PlasTrace_INSTALL_NETWORK_RETRY_DELAY; do
  [[ "$PF_NETWORK_KEYS" == *":$PF_KEY:"* ]] || { printf 'Missing installation network setting: %s\n' "$PF_KEY" >&2; exit 2; }
  printf '%s=%s\n' "$PF_KEY" "${!PF_KEY}" >> "$PF_INSTALL_LOG"
done
PF_BOOT_LOG_DIR=$(mktemp -d -- "$PF_PREFIX/logs/bootstrap-XXXXXXXX")
PF_BOOT_COMMAND_ID=0

pf_bootstrap_command() {
  local pf_attempts="$1"; shift
  local pf_attempt=1 pf_exit_status pf_output
  local -a pf_command=("$@")
  PF_BOOT_COMMAND_ID=$((PF_BOOT_COMMAND_ID+1))
  while (( pf_attempt <= pf_attempts )); do
    # A previous attempt may have created a managed environment before failing.
    if [[ "${pf_command[0]}" == "$PF_MANAGER" && "${pf_command[1]:-}" == create && -d "$PF_PREFIX/environments/runtime/conda-meta" ]]; then
      pf_command[1]=install
    fi
    pf_output="$PF_BOOT_LOG_DIR/command-$PF_BOOT_COMMAND_ID-attempt-$pf_attempt.log"
    printf '\n[bootstrap command %s attempt %s/%s] $ ' "$PF_BOOT_COMMAND_ID" "$pf_attempt" "$pf_attempts" >> "$PF_INSTALL_LOG"
    printf '%q ' "${pf_command[@]}" >> "$PF_INSTALL_LOG"
    printf '\n' >> "$PF_INSTALL_LOG"
    if "${pf_command[@]}" > "$pf_output" 2>&1; then pf_exit_status=0; else pf_exit_status=$?; fi
    cat -- "$pf_output" >> "$PF_INSTALL_LOG"
    printf '\n[command finished] exit=%s output=%s\n' "$pf_exit_status" "$pf_output" >> "$PF_INSTALL_LOG"
    (( pf_exit_status == 0 )) && return 0
    if (( pf_attempt < pf_attempts )) &&
      ! grep -Eiq -f "$PF_SOURCE/resources/install-permanent-errors.txt" "$pf_output" && {
      grep -Eiq -f "$PF_SOURCE/resources/install-network-errors.txt" "$pf_output" ||
      { [[ "${pf_command[0]##*/}" == curl ]] && [[ "$pf_exit_status" =~ ^(5|6|7|18|28|52|55|56)$ ]]; }
    }; then
      printf 'Temporary network error; retrying installation download (%s/%s). Log: %s\n' "$((pf_attempt+1))" "$pf_attempts" "$PF_INSTALL_LOG"
      printf '[network retry] next_attempt=%s delay_seconds=%s\n' "$((pf_attempt+1))" "$PlasTrace_INSTALL_NETWORK_RETRY_DELAY" >> "$PF_INSTALL_LOG"
      sleep "$PlasTrace_INSTALL_NETWORK_RETRY_DELAY"
      pf_attempt=$((pf_attempt+1))
    else
      # Print the complete failed command, including the original traceback.
      cat -- "$pf_output" >&2
      printf 'Runtime preparation failed (exit %s, attempt %s/%s). See %s and %s\n' "$pf_exit_status" "$pf_attempt" "$pf_attempts" "$pf_output" "$PF_INSTALL_LOG" >&2
      return "$pf_exit_status"
    fi
  done
}

pf_bootstrap_run() { pf_bootstrap_command 1 "$@"; }
pf_bootstrap_network_run() { pf_bootstrap_command "$PlasTrace_INSTALL_NETWORK_ATTEMPTS" "$@"; }

PF_CHANNEL_ARGS=(-c conda-forge -c bioconda)
if [[ -n "$PF_CHANNEL_BASE" || -n "$PF_PIP_INDEX" ]]; then
  command -v curl >/dev/null || { printf '%s\n' 'curl is required to check the selected package mirrors.' >&2; exit 2; }
fi
if [[ -n "$PF_CHANNEL_BASE" ]]; then
  PF_CHANNEL_BASE="${PF_CHANNEL_BASE%/}"
  PF_CHANNEL_ARGS=(-c "$PF_CHANNEL_BASE/conda-forge" -c "$PF_CHANNEL_BASE/bioconda")
  # Test the channels on this actual installation node, not a different login host.
  for PF_CHANNEL in conda-forge bioconda; do
    for PF_SUBDIR in linux-64 noarch; do
      printf 'Checking package channel: %s/%s/%s\n' "$PF_CHANNEL_BASE" "$PF_CHANNEL" "$PF_SUBDIR"
      pf_bootstrap_network_run curl --fail --silent --show-error --head --location \
        --connect-timeout 10 --max-time 20 "$PF_CHANNEL_BASE/$PF_CHANNEL/$PF_SUBDIR/repodata.json"
    done
  done
fi
if [[ -n "$PF_PIP_INDEX" ]]; then
  PF_PIP_INDEX="${PF_PIP_INDEX%/}"
  # The two upstream tools come from this archive; probe a remaining runtime dependency.
  for PF_PACKAGE in numpy; do
    printf 'Checking Python package index: %s/%s/\n' "$PF_PIP_INDEX" "$PF_PACKAGE"
    pf_bootstrap_network_run curl --fail --silent --show-error --head --location \
      --connect-timeout 10 --max-time 20 "$PF_PIP_INDEX/$PF_PACKAGE/"
  done
fi

if [[ -z "$PF_MANAGER" ]]; then
  PF_MANAGER=$(command -v micromamba || command -v mamba || command -v conda || true)
fi
if [[ -z "$PF_MANAGER" ]]; then
  command -v curl >/dev/null && command -v tar >/dev/null || {
    printf '%s\n' 'Install curl and tar, or provide --manager with a Conda/Mamba executable.' >&2; exit 2;
  }
  # Only the dedicated bootstrap directory is written before Python validation.
  [[ "$PF_PREFIX" != / && "$PF_PREFIX" != "$HOME" && -n "$PF_PREFIX" ]] || exit 2
  PF_BOOTSTRAP="$PF_PREFIX/bootstrap"
  mkdir -p -- "$PF_BOOTSTRAP"
  pf_bootstrap_network_run curl --fail --location --retry 3 'https://micro.mamba.pm/api/micromamba/linux-64/latest' \
    --output "$PF_BOOTSTRAP/micromamba.tar.bz2"
  pf_bootstrap_run tar -xjf "$PF_BOOTSTRAP/micromamba.tar.bz2" -C "$PF_BOOTSTRAP" bin/micromamba
  PF_MANAGER="$PF_BOOTSTRAP/bin/micromamba"
fi

PF_RUNTIME="$PF_PREFIX/environments/runtime"
PF_BOOT_ARGS=(create)
if [[ -d "$PF_RUNTIME/conda-meta" ]]; then PF_BOOT_ARGS=(install); fi
export MAMBA_ROOT_PREFIX="$PF_PREFIX/package-cache"
pf_bootstrap_network_run "$PF_MANAGER" "${PF_BOOT_ARGS[@]}" -y \
  --prefix "$PF_RUNTIME" --override-channels "${PF_CHANNEL_ARGS[@]}" \
  python=3.12 snakemake=9.27.0 pip
exec "$PF_RUNTIME/bin/python" -I -B -u "$PF_SOURCE/scripts/setup_distribution.py" \
  "${PF_ARGS[@]}" --manager "$PF_MANAGER" --runtime-prepared
