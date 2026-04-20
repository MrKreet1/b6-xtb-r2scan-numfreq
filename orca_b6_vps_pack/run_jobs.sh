#!/usr/bin/env bash
#
# Универсальный запуск ORCA входных файлов в пакетном режиме.
# Скрипт читает путь к бинарнику ORCA из settings.json и
# выполняет все .inp‑файлы в указанном каталоге.
# Доступна параллельная обработка для экономии времени.

set -euo pipefail

if [ $# -lt 1 ]; then
  echo "Использование: $0 <jobs_dir> [parallel_jobs] [master_log]" >&2
  echo "Например: $0 jobs/01_xtb 8 xtb_master.log" >&2
  exit 1
fi

JOBS_DIR="$1"
PARALLEL_JOBS="${2:-1}"
MASTER_LOG="${3:-run_jobs_master.log}"

# Считываем путь к ORCA из settings.json
ORCA_PATH=$(python3 - <<'PY'
import json, os
cfg = json.load(open('settings.json'))
print(cfg['orca_path'])
PY
)

if [ ! -x "$ORCA_PATH" ]; then
  echo "Не найден исполняемый файл ORCA: $ORCA_PATH" >&2
  exit 1
fi

# Функция запуска одного задания
run_one() {
  local idx="$1"; local total="$2"; local inp_path="$3"
  local inp_abs="$(readlink -f "$inp_path")"
  local inp_dir="$(dirname "$inp_abs")"
  local inp_file="$(basename "$inp_abs")"
  local base="${inp_file%.inp}"
  local out="$inp_dir/${base}.out"
  local status_file=".status/${base}.running"

  # Если есть успешный выходной файл — пропускаем
  if [ -f "$out" ] && grep -q "ORCA TERMINATED NORMALLY" "$out"; then
    echo "[$(date '+%F %T')] [SKIP $idx/$total] $inp_path" | tee -a "$MASTER_LOG"
    return 0
  fi

  echo "$inp_abs" > "$status_file"
  echo "[$(date '+%F %T')] [RUN  $idx/$total] $inp_path" | tee -a "$MASTER_LOG"

  # Запуск в отдельном процессе
  (
    set +e
    cd "$inp_dir"
    "$ORCA_PATH" "$inp_file" > "${base}.out" 2>&1
    rc=$?
    set -e
    if [ "$rc" -ne 0 ] || ! grep -q "ORCA TERMINATED NORMALLY" "${base}.out"; then
      echo "[$(date '+%F %T')] [FAIL $idx/$total] $inp_path rc=$rc" | tee -a "$MASTER_LOG"
      rm -f "$status_file"
      return 1
    else
      echo "[$(date '+%F %T')] [DONE $idx/$total] $inp_path" | tee -a "$MASTER_LOG"
      rm -f "$status_file"
      return 0
    fi
  )
}

# Собираем все .inp‑файлы
mapfile -t INPUTS < <(find "$JOBS_DIR" -type f -name '*.inp' | sort)
TOTAL="${#INPUTS[@]}"
if [ "$TOTAL" -eq 0 ]; then
  echo "В каталоге $JOBS_DIR нет входных файлов .inp" >&2
  exit 1
fi

mkdir -p .status
echo "[$(date '+%F %T')] START jobs_dir=$JOBS_DIR total=$TOTAL parallel=$PARALLEL_JOBS" | tee -a "$MASTER_LOG"

fail=0
running=0

for i in "${!INPUTS[@]}"; do
  idx=$((i+1)); inp="${INPUTS[$i]}"
  # Ожидаем свободный слот
  while [ "$running" -ge "$PARALLEL_JOBS" ]; do
    sleep 2
    running=$(jobs -rp | wc -l)
  done
  # Запуск в фоне
  run_one "$idx" "$TOTAL" "$inp" &
  running=$((running + 1))
done

# Ожидаем завершения всех
wait || fail=1

echo "[$(date '+%F %T')] FINISH jobs_dir=$JOBS_DIR fail=$fail" | tee -a "$MASTER_LOG"
exit "$fail"