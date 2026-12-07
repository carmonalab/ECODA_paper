#!/bin/bash
# Dataset-specific preprocessing gate. Independent hooks are submitted in one
# wave; only GongSharma cap -> CombinedPBMC is serialized.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../slurm_config.sh"
source "${SCRIPT_DIR}/../utils/bash/ecoda_runtime.sh"
export ECODA_GATE_STAGE=stage2
source "${SCRIPT_DIR}/../utils/bash/sync_status_email.sh"
source "${SCRIPT_DIR}/../utils/bash/ecoda_run_common.sh"
cd "${PROJECT_ROOT}"
# step|job-name|time|cpus|default-memory|executor|scientific-worker|outputs|dependency
stage2_step_table() {
  printf '%s\n' \
    "gongsharma_cap|gongsharma_cap|02:00:00|4|128G|python|1.1.1_subset_gongsharma.py|${HPC_SCRATCH_DIR}/Gongsharma_cmv_young_males/data/SoundLife_YoungAdult_Male_CMVneg.h5ad;${HPC_SCRATCH_DIR}/Gongsharma_cmv_young_males/data/SoundLife_YoungAdult_Male_CMVpos.h5ad|-" \
    "gongsharma_cap_old_males|gongsharma_cap_om|02:00:00|4|128G|python_gongsharma|1.1.1_subset_gongsharma.py|${HPC_SCRATCH_DIR}/Gongsharma_cmv_old_males/data/SoundLife_OlderAdult_Male_CMVneg.h5ad;${HPC_SCRATCH_DIR}/Gongsharma_cmv_old_males/data/SoundLife_OlderAdult_Male_CMVpos.h5ad|-" \
    "gongsharma_cap_young_females|gongsharma_cap_yf|02:00:00|4|128G|python_gongsharma|1.1.1_subset_gongsharma.py|${HPC_SCRATCH_DIR}/Gongsharma_cmv_young_females/data/SoundLife_YoungAdult_Female_CMVneg.h5ad;${HPC_SCRATCH_DIR}/Gongsharma_cmv_young_females/data/SoundLife_YoungAdult_Female_CMVpos.h5ad|-" \
    "gongsharma_cap_old_females|gongsharma_cap_of|02:00:00|4|128G|python_gongsharma|1.1.1_subset_gongsharma.py|${HPC_SCRATCH_DIR}/Gongsharma_cmv_old_females/data/SoundLife_OlderAdult_Female_CMVneg.h5ad;${HPC_SCRATCH_DIR}/Gongsharma_cmv_old_females/data/SoundLife_OlderAdult_Female_CMVpos.h5ad|-" \
    "combinedpbmc|combine_pbmc|01:00:00|16|256G|python_module|1.2.1_create_combinedpbmc_dataset.py|${HPC_SCRATCH_DIR}/CombinedPBMC/data/combined_pbmc.h5ad|gongsharma_cap" \
    "joanito|joanito_prep|01:00:00|4|64G|r|1.3.1_prepare_joanito.R|${HPC_SCRATCH_DIR}/Joanito/data/@JOANITO_INPUT;${HPC_SCRATCH_DIR}/_debug/data/JoaI_2022_35773407_debug_5samples.h5ad|-" \
    "kfoury_lowres_ct|kfoury_lowres_ct|01:00:00|4|64G|r|1.4.1_create_kfoury_lowres_ct.R|${HPC_SCRATCH_DIR}/Kfoury/data/Kfoury_2021_34719426.rds|-" \
    "myocardial_counts|myocardial_prep|01:00:00|4|32G|python_force|1.5.1_reconstruct_myocardial_counts.py|${HPC_SCRATCH_DIR}/Myocardial_infarction/data/Myocardial_Infarc_2.h5ad|-" \
    "bassez_cellsubtype|bassez_fill_subtype|01:00:00|4|64G|r|1.6.1_fill_bassez_cellsubtype.R|${HPC_SCRATCH_DIR}/Bassez/data/BassezA_2021_33958794whole.rds|-" \
    "bassez_h5ad_metadata|bassez_metadata|04:00:00|1|16G|python_bassez_metadata|bassez_h5ad_metadata.py|@BASSEZ_METADATA_OUTPUTS|-" \
    "alzheimer_donor_assay|alzheimer_donor_assay|02:00:00|2|64G|python_alzheimer|1.7.1_create_alzheimer_donor_assay.py|${HPC_SCRATCH_DIR}/Alzheimer/data/SEAAD_Alzheimer_donor_assay.h5ad|-" \
    "kidney_kpmp_gtf_filter|kidney_kpmp_gtf|01:00:00|4|64G|python|1.8.1_filter_kidney_kpmp_gtf.py|${HPC_SCRATCH_DIR}/Kidney_KPMP_full/derived/gtf_harmonized_20261207_v1/Kidney_KPMP_full.h5ad|-"
}

stage2_step_config() {
  local wanted="${1:-}" row
  local row_step row_job row_time row_cpus row_memory row_executor
  local row_worker row_outputs row_dependency joanito_input
  [[ $# -eq 1 ]] || return 1
  while IFS= read -r row; do
    IFS='|' read -r row_step row_job row_time row_cpus row_memory \
      row_executor row_worker row_outputs row_dependency <<< "${row}"
    [[ "${row_step}" == "${wanted}" ]] || continue
    [[ -n "${row_job}" && -n "${row_time}" && -n "${row_cpus}" &&
       -n "${row_memory}" && -n "${row_executor}" && -n "${row_worker}" &&
       -n "${row_outputs}" && -n "${row_dependency}" ]] || return 1
    case "${row_outputs}" in
      '@BASSEZ_METADATA_OUTPUTS')
        stage2_source_bassez_helper || return 1
        row_outputs="$(stage2_bassez_metadata_outputs)" || return 1
        ;;
      *'@JOANITO_INPUT'*)
        joanito_input="$(ecoda_view_input_name Joanito batch_effect_uncorrected)" ||
          return 1
        row_outputs="${row_outputs/@JOANITO_INPUT/${joanito_input}}"
        ;;
    esac
    printf '%s|%s|%s|%s|%s|%s|%s|%s|%s\n' \
      "${row_step}" "${row_job}" "${row_time}" "${row_cpus}" "${row_memory}" \
      "${row_executor}" "${row_worker}" "${row_outputs}" "${row_dependency}"
    return 0
  done < <(stage2_step_table)
  return 1
}

stage2_source_bassez_helper() {
  local helper="${ECODA_SOURCE_ROOT:-${PROJECT_ROOT}}/src/2_dataset_specific_preprocessing/bassez_metadata_step.sh"
  [[ -f "${helper}" && ! -L "${helper}" && -r "${helper}" ]] || return 1
  source "${helper}"
}

if [[ "${1:-}" == "--step-config" ]]; then
  [[ $# -eq 2 ]] || {
    echo "ERROR: --step-config requires exactly one Stage 2 step." >&2
    exit 2
  }
  stage2_step_config "$2" || {
    echo "ERROR: unknown or malformed Stage 2 step: $2" >&2
    exit 1
  }
  exit 0
fi

DATASETS_ARG=""
DATASETS_SET=0
DATASETS_OPTION_KIND=""
STEPS_ARG=""
STEPS_SET=0
BASSEZ_REFERENCE=""
DERIVATIVE_RELEASE=""
FORCE_ARG=0
SYNC_ONLY_RUN=""
SYNC_ONLY_SET=0
MEMORY="${STAGE2_MEM:-}"
MEMORY_SET=0
if [[ -n "${MEMORY}" ]]; then MEMORY_SET=1; fi
MAX_MEMORY="${STAGE2_MEM_MAX:-500G}"
PARTITION="${SLURM_PARTITION}"
RUNTIME_EXPORT=""
THROTTLE="${MAX_NUM_CHUNKS_PARALLEL}"
SOURCE_ROOT="${ECODA_SOURCE_ROOT:-}"
SOURCE_MANIFEST_ORIGINAL="${ECODA_SOURCE_MANIFEST:-}"
SOURCE_MANIFEST_RUN=""
RUNTIME_IDENTITY=""


usage() {
  cat <<'EOF'
Usage: 1_submit_hpc.sh [--datasets LIST] [--steps LIST] [--force]
       [--sync-only RUN_ID] [--mem VALUE] [--max-mem VALUE]
       [--partition NAME] [--throttle N]
       [--bassez-reference TSV --derivative-release ID]

Steps: gongsharma_cap, combinedpbmc, joanito, kfoury_lowres_ct,
       myocardial_counts, bassez_cellsubtype,
       alzheimer_donor_assay (Alzheimer-only explicit selector)
       kidney_kpmp_gtf_filter (Kidney_KPMP_full-only explicit selector)
       bassez_h5ad_metadata (Bassez-only explicit selector; no --force)
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --datasets) DATASETS_ARG="${2:-}"; DATASETS_SET=1; DATASETS_OPTION_KIND="datasets"; shift 2 ;;
    --datasets=*) DATASETS_ARG="${1#*=}"; DATASETS_SET=1; DATASETS_OPTION_KIND="datasets"; shift ;;
    --ds_name) DATASETS_ARG="${2:-}"; DATASETS_SET=1; DATASETS_OPTION_KIND="ds_name"; shift 2 ;;
    --ds_name=*) DATASETS_ARG="${1#*=}"; DATASETS_SET=1; DATASETS_OPTION_KIND="ds_name"; shift ;;
    --steps) STEPS_ARG="${2:-}"; STEPS_SET=1; shift 2 ;;
    --steps=*) STEPS_ARG="${1#*=}"; STEPS_SET=1; shift ;;
    --bassez-reference) BASSEZ_REFERENCE="${2:-}"; shift 2 ;;
    --derivative-release) DERIVATIVE_RELEASE="${2:-}"; shift 2 ;;
    --force) FORCE_ARG=1; shift ;;
    --sync-only) SYNC_ONLY_RUN="${2:-}"; SYNC_ONLY_SET=1; shift 2 ;;
    --sync-only=*) SYNC_ONLY_RUN="${1#*=}"; SYNC_ONLY_SET=1; shift ;;
    --mem) MEMORY="${2:-}"; MEMORY_SET=1; shift 2 ;;
    --mem=*) MEMORY="${1#*=}"; MEMORY_SET=1; shift ;;
    --max-mem) MAX_MEMORY="${2:-}"; shift 2 ;;
    --max-mem=*) MAX_MEMORY="${1#*=}"; shift ;;
    --partition) PARTITION="${2:-}"; shift 2 ;;
    --partition=*) PARTITION="${1#*=}"; shift ;;
    --throttle) THROTTLE="${2:-}"; shift 2 ;;
    --throttle=*) THROTTLE="${1#*=}"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown argument: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ -n "${SYNC_ONLY_RUN}" && ${FORCE_ARG} -eq 1 ]]; then
  echo "ERROR: --sync-only cannot be combined with --force." >&2
  exit 1
fi
if ! command -v jq >/dev/null 2>&1; then
  echo "ERROR: jq is required for Stage 2 selection." >&2
  exit 1
fi

if [[ ${DATASETS_SET} -eq 1 && -z "${DATASETS_ARG}" ]]; then
  echo "ERROR: --datasets must not be empty." >&2
  exit 1
fi
if [[ ${STEPS_SET} -eq 1 && -z "${STEPS_ARG}" ]]; then
  echo "ERROR: --steps must not be empty." >&2
  exit 1
fi
if [[ ${SYNC_ONLY_SET} -eq 1 && -z "${SYNC_ONLY_RUN}" ]]; then
  echo "ERROR: --sync-only requires a run ID." >&2
  exit 1
fi

ALZHEIMER_STEP="alzheimer_donor_assay"
KIDNEY_GTF_STEP="kidney_kpmp_gtf_filter"
BASSEZ_METADATA_STEP="bassez_h5ad_metadata"
bassez_metadata_requested=0
case ",${STEPS_ARG}," in *,${BASSEZ_METADATA_STEP},*) bassez_metadata_requested=1 ;; esac
if [[ ${bassez_metadata_requested} -eq 1 || -n "${BASSEZ_REFERENCE}" || -n "${DERIVATIVE_RELEASE}" ]]; then
  if [[ "${DATASETS_OPTION_KIND}" != datasets || "${DATASETS_ARG}" != Bassez ||
        "${STEPS_ARG}" != "${BASSEZ_METADATA_STEP}" || -z "${BASSEZ_REFERENCE}" ||
        -z "${DERIVATIVE_RELEASE}" || -n "${SYNC_ONLY_RUN}" || ${FORCE_ARG} -ne 0 ]]; then
    echo "ERROR: Bassez metadata repair requires only --datasets Bassez --steps bassez_h5ad_metadata --bassez-reference TSV --derivative-release ID, without --force or --sync-only." >&2
    exit 1
  fi
fi
alzheimer_dataset_requested=0
alzheimer_step_requested=0
case ",${DATASETS_ARG}," in
  *,Alzheimer,*) alzheimer_dataset_requested=1 ;;
esac
case ",${STEPS_ARG}," in
  *,${ALZHEIMER_STEP},*) alzheimer_step_requested=1 ;;
esac
if [[ ${alzheimer_dataset_requested} -eq 1 || ${alzheimer_step_requested} -eq 1 ]]; then
  if [[ ${DATASETS_SET} -ne 1 || ${STEPS_SET} -ne 1 ||
        "${DATASETS_OPTION_KIND}" != "datasets" ||
        "${DATASETS_ARG}" != "Alzheimer" ||
        "${STEPS_ARG}" != "${ALZHEIMER_STEP}" ]]; then
    echo "ERROR: ${ALZHEIMER_STEP} requires exactly --datasets Alzheimer --steps ${ALZHEIMER_STEP}." >&2
    exit 1
  fi
fi
kidney_dataset_requested=0
kidney_step_requested=0
case ",${DATASETS_ARG}," in
  *,Kidney_KPMP_full,*) kidney_dataset_requested=1 ;;
esac
case ",${STEPS_ARG}," in
  *,${KIDNEY_GTF_STEP},*) kidney_step_requested=1 ;;
esac
if [[ ${kidney_dataset_requested} -eq 1 || ${kidney_step_requested} -eq 1 ]]; then
  if [[ ${DATASETS_SET} -ne 1 || ${STEPS_SET} -ne 1 ||
        "${DATASETS_OPTION_KIND}" != "datasets" ||
        "${DATASETS_ARG}" != "Kidney_KPMP_full" ||
        "${STEPS_ARG}" != "${KIDNEY_GTF_STEP}" ]]; then
    echo "ERROR: ${KIDNEY_GTF_STEP} requires exactly --datasets Kidney_KPMP_full --steps ${KIDNEY_GTF_STEP}." >&2
    exit 1
  fi
fi

stage2_abort() {
  local reason="$1"
  local cleanup_rc=0
  if [[ -n "${ECODA_RUN_ROOT:-}" ]]; then
    if [[ -f "${ECODA_RUN_ROOT}/manifests/bassez_metadata.json" ]] &&
       type stage2_bassez_metadata_fail_owners >/dev/null 2>&1; then
      stage2_bassez_metadata_fail_owners "${reason}" || cleanup_rc=1
    else
      ecoda_owner_finalize_tracked FAIL "${reason}" || cleanup_rc=1
    fi
    ecoda_set_run_state FAIL "${reason}" || cleanup_rc=1
  fi
  echo "ERROR: ${reason}" >&2
  exit 1
}


stage2_load_bound_run() {
  local source_manifest="${ECODA_RUN_ROOT}/manifests/source.manifest"
  local identity="${ECODA_RUN_ROOT}/manifests/runtime.identity"
  local source_root source_manifest_original runtime_image runtime_manifest
  local snapshot_root
  [[ -f "${source_manifest}" && ! -L "${source_manifest}" &&
     -r "${source_manifest}" ]] || return 2
  [[ -f "${identity}" && ! -L "${identity}" && -r "${identity}" ]] || return 2
  source_root="$(_ecoda_runtime_require_manifest_value "${source_manifest}" SOURCE_ROOT)" || return 1
  [[ "${source_root}" = /* && "${source_root}" == */tree ]] || return 1
  snapshot_root="${source_root%/tree}"
  source_manifest_original="${snapshot_root}/identity/source.manifest"
  [[ -f "${source_manifest_original}" && ! -L "${source_manifest_original}" &&
     -r "${source_manifest_original}" ]] || return 1
  cmp -s "${source_manifest}" "${source_manifest_original}" || return 1
  runtime_image="$(_ecoda_runtime_require_manifest_value "${identity}" RUNTIME_IMAGE)" || return 1
  runtime_manifest="$(_ecoda_runtime_require_manifest_value "${identity}" RUNTIME_MANIFEST)" || return 1
  [[ "${runtime_image}" = /* && "${runtime_manifest}" = /* ]] || return 1
  SOURCE_ROOT="${source_root}"
  SOURCE_MANIFEST_ORIGINAL="${source_manifest_original}"
  SOURCE_MANIFEST_RUN="${source_manifest}"
  RUNTIME_IDENTITY="${identity}"
  export ECODA_SOURCE_ROOT="${SOURCE_ROOT}"
  export ECODA_SOURCE_MANIFEST="${SOURCE_MANIFEST_ORIGINAL}"
  export ECODA_SOURCE_SNAPSHOT_REQUIRED=1
  export ECODA_AUX_ROOT="${SOURCE_ROOT%/}/aux"
  export ECODA_RUNTIME_IMAGE="${runtime_image}"
  export ECODA_RUNTIME_MANIFEST="${runtime_manifest}"
  export ECODA_RUNTIME_IDENTITY="${RUNTIME_IDENTITY}"
  export ECODA_RUN_ID="${RUN_ID}" ECODA_RUN_ROOT="${ECODA_RUN_ROOT}"
  export ECODA_RUNTIME_MODE=apptainer
  LOGS_DIR="${ECODA_LOGS_DIR:-${LOGS_DIR:-${ECODA_RUN_ROOT}/logs}}"
  export LOGS_DIR ECODA_LOGS_DIR="${LOGS_DIR}"
  return 0
}

stage2_record_identity_metadata() {
  local source_commit source_archive source_archive_sha source_config source_datasets
  local source_toml source_lock source_aux source_branch tmp
  local runtime_image runtime_manifest image_sha manifest_sha image_size manifest_size
  local image_toml image_lock
  source_commit="$(_ecoda_runtime_require_manifest_value "${SOURCE_MANIFEST_RUN}" SOURCE_COMMIT)" || return 1
  source_archive="$(_ecoda_runtime_require_manifest_value "${SOURCE_MANIFEST_RUN}" SOURCE_ARCHIVE_PATH)" || return 1
  source_archive_sha="$(_ecoda_runtime_require_manifest_value "${SOURCE_MANIFEST_RUN}" SOURCE_ARCHIVE_SHA256)" || return 1
  source_config="$(_ecoda_runtime_require_manifest_value "${SOURCE_MANIFEST_RUN}" CONFIG_HELPER_SHA256)" || return 1
  source_datasets="$(_ecoda_runtime_require_manifest_value "${SOURCE_MANIFEST_RUN}" DATASETS_SHA256)" || return 1
  source_toml="$(_ecoda_runtime_require_manifest_value "${SOURCE_MANIFEST_RUN}" PIXI_TOML_SHA256)" || return 1
  source_lock="$(_ecoda_runtime_require_manifest_value "${SOURCE_MANIFEST_RUN}" PIXI_LOCK_SHA256)" || return 1
  source_aux="$(_ecoda_runtime_require_manifest_value "${SOURCE_MANIFEST_RUN}" AUX_ROOT)" || return 1
  source_branch="$(_ecoda_runtime_require_manifest_value "${SOURCE_MANIFEST_RUN}" SCGATE_DB_BRANCH)" || return 1
  runtime_image="$(_ecoda_runtime_require_manifest_value "${RUNTIME_IDENTITY}" RUNTIME_IMAGE)" || return 1
  runtime_manifest="$(_ecoda_runtime_require_manifest_value "${RUNTIME_IDENTITY}" RUNTIME_MANIFEST)" || return 1
  image_sha="$(_ecoda_runtime_require_manifest_value "${RUNTIME_IDENTITY}" RUNTIME_IMAGE_SHA256)" || return 1
  manifest_sha="$(_ecoda_runtime_require_manifest_value "${RUNTIME_IDENTITY}" RUNTIME_MANIFEST_SHA256)" || return 1
  image_size="$(_ecoda_runtime_require_manifest_value "${RUNTIME_IDENTITY}" RUNTIME_IMAGE_SIZE)" || return 1
  manifest_size="$(_ecoda_runtime_require_manifest_value "${RUNTIME_IDENTITY}" RUNTIME_MANIFEST_SIZE)" || return 1
  image_toml="$(_ecoda_runtime_manifest_value "${RUNTIME_IDENTITY}" IMAGE_PIXI_TOML_SHA256 2>/dev/null || true)"
  image_lock="$(_ecoda_runtime_manifest_value "${RUNTIME_IDENTITY}" IMAGE_PIXI_LOCK_SHA256 2>/dev/null || true)"
  tmp="${ECODA_RUN_ROOT}/metadata.tmp.$$"
  {
    cat "${ECODA_RUN_ROOT}/metadata"
    printf 'SOURCE_MANIFEST=%s\nSOURCE_MANIFEST_COPY=%s\nSOURCE_ROOT=%s\nSOURCE_COMMIT=%s\nSOURCE_ARCHIVE_PATH=%s\nSOURCE_ARCHIVE_SHA256=%s\nSOURCE_CONFIG_HELPER_SHA256=%s\nSOURCE_DATASETS_SHA256=%s\nSOURCE_PIXI_TOML_SHA256=%s\nSOURCE_PIXI_LOCK_SHA256=%s\nSOURCE_AUX_ROOT=%s\nSOURCE_SCGATE_DB_BRANCH=%s\n' \
      "${SOURCE_MANIFEST_ORIGINAL}" "${SOURCE_MANIFEST_RUN}" "${SOURCE_ROOT}" \
      "${source_commit}" "${source_archive}" "${source_archive_sha}" \
      "${source_config}" "${source_datasets}" "${source_toml}" "${source_lock}" \
      "${source_aux}" "${source_branch}"
    printf 'RUNTIME_IDENTITY=%s\nRUNTIME_IMAGE=%s\nRUNTIME_MANIFEST=%s\nRUNTIME_IMAGE_SHA256=%s\nRUNTIME_MANIFEST_SHA256=%s\nRUNTIME_IMAGE_SIZE=%s\nRUNTIME_MANIFEST_SIZE=%s\n' \
      "${RUNTIME_IDENTITY}" "${runtime_image}" "${runtime_manifest}" \
      "${image_sha}" "${manifest_sha}" "${image_size}" "${manifest_size}"
    [[ -n "${image_toml}" ]] && printf 'IMAGE_PIXI_TOML_SHA256=%s\n' "${image_toml}"
    [[ -n "${image_lock}" ]] && printf 'IMAGE_PIXI_LOCK_SHA256=%s\n' "${image_lock}"
  } > "${tmp}" || {
    rm -f "${tmp}"
    return 1
  }
  mv -f "${tmp}" "${ECODA_RUN_ROOT}/metadata" || {
    rm -f "${tmp}"
    return 1
  }
}

stage2_artifact_record_valid() {
  local path="$1"
  local producer="$2"
  local record
  record="$(ecoda_artifact_record_path "${path}" "${RUN_ID}" 2>/dev/null || true)"
  [[ -n "${record}" && -f "${record}" && ! -L "${record}" ]] || return 1
  ecoda_validate_artifact_record "${path}" "${producer}" "${RUN_ID}"
}

stage2_artifact_record_write() {
  local path="$1"
  local producer="$2"
  ecoda_write_artifact_record "${path}" "${producer}" "${RUN_ID}" >/dev/null
}

stage2_alzheimer_input_path() {
  printf '%s/Alzheimer/data/SEAAD_Alzheimer.h5ad' "${HPC_SCRATCH_DIR}"
}

stage2_alzheimer_destination_safe() {
  local path="$1"
  local raw parent
  raw="$(stage2_alzheimer_input_path)"
  parent="$(dirname "${path}")"
  [[ "${path}" != "${raw}" ]] || return 1
  [[ ! -L "${path}" ]] || return 1
  [[ -d "${parent}" && ! -L "${parent}" ]] || return 1
  if [[ -e "${path}" ]] && [[ "${path}" -ef "${raw}" ]]; then
    return 1
  fi
}

stage2_kidney_gtf_input_path() {
  printf '%s/Kidney_KPMP_full/data/Kidney_KPMP_full.h5ad' "${HPC_SCRATCH_DIR}"
}

stage2_kidney_gtf_destination_safe() {
  local path="$1"
  local raw
  raw="$(stage2_kidney_gtf_input_path)"
  [[ "${path}" != "${raw}" ]] || return 1
  [[ ! -L "${path}" ]] || return 1
  if [[ -e "${path}" ]] && [[ "${path}" -ef "${raw}" ]]; then
    return 1
  fi
}

stage2_semantic_output_valid() {
  local step="$1"
  local path="$2"
  case "${step}" in
    bassez_h5ad_metadata)
      stage2_source_bassez_helper || return 1
      stage2_bassez_metadata_validate "${path}"
      ;;
    alzheimer_donor_assay)
      local validator raw
      validator="${SOURCE_ROOT}/src/2_dataset_specific_preprocessing/1.7.1_create_alzheimer_donor_assay.py"
      raw="$(stage2_alzheimer_input_path)"
      [[ -f "${validator}" && ! -L "${validator}" && -r "${validator}" ]] || return 1
      "${PYTHON_BIN}" "${validator}" \
        --input-file "${raw}" \
        --output-file "${path}" \
        --expected-samples 104 \
        --expected-donors 83 \
        --expected-assay-counts "10x3v3=83,10xmultiome=21" \
        --expected-sex-counts "female=59,male=45" \
        --require-example-ids \
        --validate-only
      ;;
    *)
      ecoda_validate_stage2_output "${step}" "${path}"
      ;;
  esac
}


step_script() {
  if [[ -n "${SOURCE_ROOT:-}" ]]; then
    printf '%s/src/2_dataset_specific_preprocessing/1.submit.sh\n' "${SOURCE_ROOT}"
  else
    printf '%s/1.submit.sh\n' "${SCRIPT_DIR}"
  fi
}

step_outputs() {
  local row_step row_job row_time row_cpus row_memory row_executor
  local row_worker outputs row_dependency
  local row
  row="$(stage2_step_config "$1")" || return 1
  IFS='|' read -r row_step row_job row_time row_cpus row_memory row_executor \
    row_worker outputs row_dependency <<< "${row}"
  printf '%s\n' "${outputs}"
}

step_dependency() {
  local row_step row_job row_time row_cpus row_memory row_executor
  local row_worker row_outputs dependency row
  row="$(stage2_step_config "$1")" || return 1
  IFS='|' read -r row_step row_job row_time row_cpus row_memory row_executor \
    row_worker row_outputs dependency <<< "${row}"
  printf '%s\n' "${dependency}"
}


if [[ -n "${SYNC_ONLY_RUN}" ]]; then
  ecoda_open_run "${SYNC_ONLY_RUN}" || exit 1
  RUN_ID="${ECODA_RUN_ID}"
  set +e
  stage2_load_bound_run
  bound_rc=$?
  set -e
  if [[ ${bound_rc} -eq 2 ]]; then
    stage2_abort "legacy_source_unpinned"
  fi
  [[ ${bound_rc} -eq 0 ]] ||
    stage2_abort "Stage 2 run-bound source/runtime identity is invalid"
  if [[ -f "${ECODA_RUN_ROOT}/manifests/bassez_metadata.json" ]]; then
    stage2_source_bassez_helper && stage2_bassez_metadata_load ||
      stage2_abort "Stage 2 Bassez metadata binding is invalid"
  fi
  ecoda_runtime_validate_bound_run ||
    stage2_abort "Stage 2 run-bound runtime validation failed"
  RUNTIME_EXPORT="$(ecoda_runtime_export_csv stage2 0)" ||
    stage2_abort "Stage 2 run-bound runtime export construction failed"
  RUNTIME_EXPORT="${RUNTIME_EXPORT},ECODA_RUNTIME_IDENTITY=${RUNTIME_IDENTITY},ECODA_RUN_ROOT=${ECODA_RUN_ROOT},ECODA_HOST_ENV_PREFIX=${ECODA_HOST_ENV_PREFIX:-},ECODA_AUX_ROOT=${ECODA_AUX_ROOT:-${SOURCE_ROOT%/}/aux},ECODA_LOGS_DIR=${LOGS_DIR},ECODA_SCRATCH_ROOT=${ECODA_SCRATCH_ROOT:-${HPC_SCRATCH_DIR}},ECODA_SOURCE_MANIFEST_RUN=${SOURCE_MANIFEST_RUN}"
  MANIFEST="${ECODA_RUN_ROOT}/manifests/steps.tsv"
  JOB_FILE="${ECODA_RUN_ROOT}/manifests/jobs.tsv"
  ecoda_validate_run_owned_path "${MANIFEST}" "${ECODA_RUN_ROOT}" ||
    stage2_abort "Stage 2 steps manifest is not run-owned"
  ecoda_validate_manifest "${MANIFEST}" 5 ||
    stage2_abort "Stage 2 steps manifest is invalid"
  ecoda_validate_checksum "${MANIFEST}" ||
    stage2_abort "Stage 2 steps manifest checksum is invalid"
  seen_steps=""
  pending_count=0
  failed=0
  while IFS=$'\t' read -r step script outputs dependency owner; do
    expected_script="$(step_script "${step}" 2>/dev/null || true)"
    expected_script="$(ecoda_require_source_script_path "${expected_script}" "${SOURCE_ROOT}" 2>/dev/null || true)"
    expected_outputs="$(step_outputs "${step}" 2>/dev/null || true)"
    case " ${seen_steps} " in
      *" ${step} "*) echo "ERROR: duplicate Stage 2 step: ${step}" >&2; failed=1 ;;
    esac
    [[ -n "${expected_script}" && "${script}" == "${expected_script}" ]] || {
      echo "ERROR: Stage 2 step script mismatch: ${step}" >&2
      failed=1
    }
    [[ -n "${expected_outputs}" && "${outputs}" == "${expected_outputs}" ]] || {
      echo "ERROR: Stage 2 step output mismatch: ${step}" >&2
      failed=1
    }
    expected_dependency="$(step_dependency "${step}" 2>/dev/null || true)"
    [[ "${dependency}" == "${expected_dependency}" ]] || {
      echo "ERROR: Stage 2 dependency mismatch: ${step}" >&2
      failed=1
    }
    expected_owner="-"
    [[ "${owner}" == "-" ]] || expected_owner="$(ecoda_owner_dir stage2 "${step}")"
    [[ "${owner}" == "${expected_owner}" ]] || {
      echo "ERROR: Stage 2 owner mismatch: ${step}" >&2
      failed=1
    }
    if [[ "${owner}" != "-" ]]; then
      owner_state="$(ecoda_owner_state "${owner}" 2>/dev/null || true)"
      [[ "${owner_state}" == "OK" ]] || {
        echo "ERROR: Stage 2 owner is not terminal OK: ${owner}" >&2
        failed=1
      }
      pending_count=$((pending_count + 1))
    fi
    old_ifs="${IFS}"
    IFS=';'
    read -r -a output_paths <<< "${outputs}"
    for path in "${output_paths[@]}"; do
      if stage2_artifact_record_valid "${path}" "${step}" &&
         stage2_semantic_output_valid "${step}" "${path}"; then
        continue
      fi
      if ! ecoda_validate_checksum "${path}" ||
         ! stage2_semantic_output_valid "${step}" "${path}"; then
        echo "ERROR: Stage 2 sync-only artifact failed semantic integrity: ${path}" >&2
        failed=1
      fi
    done
    IFS="${old_ifs}"
    seen_steps="${seen_steps} ${step}"
  done < "${MANIFEST}"

  if [[ -e "${JOB_FILE}" ]]; then
    ecoda_validate_run_owned_path "${JOB_FILE}" "${ECODA_RUN_ROOT}" ||
      stage2_abort "Stage 2 jobs manifest is not run-owned"
    if [[ ${pending_count} -gt 0 ]]; then
      ecoda_validate_manifest "${JOB_FILE}" 2 || {
        echo "ERROR: Stage 2 jobs manifest is invalid." >&2
        failed=1
      }
      job_count=0
      job_seen=""
      while IFS=$'\t' read -r job_step job_id; do
        job_count=$((job_count + 1))
        expected_owner="$(awk -F '\t' -v step="${job_step}" '$1 == step {print $5}' "${MANIFEST}")"
        [[ -n "${job_step}" && "${job_id}" =~ ^[0-9]+$ &&
           -n "${expected_owner}" && "${expected_owner}" != "-" ]] || failed=1
        case " ${job_seen} " in
          *" ${job_step} "*) failed=1 ;;
        esac
        job_seen="${job_seen} ${job_step}"
      done < "${JOB_FILE}"
      [[ ${job_count} -eq ${pending_count} ]] || failed=1
    elif [[ -s "${JOB_FILE}" ]]; then
      echo "ERROR: all-skipped Stage 2 run has nonempty jobs manifest." >&2
      failed=1
    fi
  elif [[ ${pending_count} -gt 0 ]]; then
    echo "ERROR: Stage 2 jobs manifest is missing for pending work." >&2
    failed=1
  fi
  if [[ ${failed} -ne 0 ]]; then
    stage2_abort "Stage 2 sync-only validation failed"
  fi
  if [[ -f "${ECODA_RUN_ROOT}/manifests/bassez_metadata.json" ]]; then
    stage2_bassez_metadata_publish || stage2_abort "Stage 2 Bassez NAS publication failed"
  fi
  ecoda_set_run_state OK "sync-only artifact and manifest validation passed" ||
    stage2_abort "failed to write Stage 2 terminal OK state"
  exit 0
fi

DATASET_NAMES=()
if [[ -n "${DATASETS_ARG}" ]]; then
  ecoda_split_csv "${DATASETS_ARG}"
  DATASET_NAMES=("${ECODA_ARRAY[@]}")
  ecoda_assert_unique_items "${DATASET_NAMES[@]}"
  for ds in "${DATASET_NAMES[@]}"; do
    ecoda_dataset_exists "${ds}" || { echo "ERROR: unknown dataset '${ds}'." >&2; exit 1; }
  done
else
  while IFS= read -r ds; do DATASET_NAMES+=("${ds}"); done < <(jq -r 'keys[] | select(startswith("_") | not)' "${DATASETS_JSON_FILE}")
fi

ALL_STEPS=()
while IFS='|' read -r table_step table_rest; do
  if [[ -n "${table_step}" && "${table_step}" != "${ALZHEIMER_STEP}" && "${table_step}" != "${KIDNEY_GTF_STEP}" && "${table_step}" != "${BASSEZ_METADATA_STEP}" ]]; then
    ALL_STEPS+=("${table_step}")
  fi
done < <(stage2_step_table)
SELECTED_STEPS=()
if [[ ${alzheimer_dataset_requested} -eq 1 ]]; then
  # The argument guard above makes this the only legal Alzheimer request.
  SELECTED_STEPS=("${ALZHEIMER_STEP}")
elif [[ ${kidney_dataset_requested} -eq 1 ]]; then
  # The argument guard above makes this the only legal Kidney KPMP GTF request.
  SELECTED_STEPS=("${KIDNEY_GTF_STEP}")
elif [[ ${bassez_metadata_requested} -eq 1 ]]; then
  SELECTED_STEPS=("${BASSEZ_METADATA_STEP}")
elif [[ -n "${STEPS_ARG}" ]]; then
  ecoda_split_csv "${STEPS_ARG}"
  SELECTED_STEPS=("${ECODA_ARRAY[@]}")
  ecoda_assert_unique_items "${SELECTED_STEPS[@]}"
else
  SELECTED_STEPS=("${ALL_STEPS[@]}")
fi
for step in "${SELECTED_STEPS[@]}"; do
  if [[ "${step}" == "${BASSEZ_METADATA_STEP}" ]]; then
    [[ ${bassez_metadata_requested} -eq 1 && ${#SELECTED_STEPS[@]} -eq 1 ]] || exit 1
  elif [[ "${step}" == "${ALZHEIMER_STEP}" ]]; then
    [[ ${alzheimer_dataset_requested} -eq 1 && ${#SELECTED_STEPS[@]} -eq 1 ]] || {
      echo "ERROR: ${ALZHEIMER_STEP} is restricted to the explicit Alzheimer selector." >&2
      exit 1
    }
  elif [[ "${step}" == "${KIDNEY_GTF_STEP}" ]]; then
    [[ ${kidney_dataset_requested} -eq 1 && ${#SELECTED_STEPS[@]} -eq 1 ]] || {
      echo "ERROR: ${KIDNEY_GTF_STEP} is restricted to the explicit Kidney_KPMP_full selector." >&2
      exit 1
    }
  else
    case " ${ALL_STEPS[*]} " in
      *" ${step} "*) ;;
      *) echo "ERROR: unknown Stage 2 step '${step}'." >&2; exit 1 ;;
    esac
  fi
done

# Dataset selection narrows fixed hooks without changing their scientific code.
# Generated datasets pull in their real prerequisites automatically.
if [[ ${alzheimer_dataset_requested} -eq 0 && ${kidney_dataset_requested} -eq 0 && -n "${DATASETS_ARG}" ]]; then
  FILTERED_STEPS=()
  for step in "${SELECTED_STEPS[@]}"; do
    keep=0
    for ds in "${DATASET_NAMES[@]}"; do
      case "${step}:${ds}" in
        gongsharma_cap:Gongsharma_cmv_young_males|gongsharma_cap:CombinedPBMC|gongsharma_cap_old_males:Gongsharma_cmv_old_males|gongsharma_cap_young_females:Gongsharma_cmv_young_females|gongsharma_cap_old_females:Gongsharma_cmv_old_females|combinedpbmc:CombinedPBMC|joanito:Joanito|joanito:_debug|kfoury_lowres_ct:Kfoury|myocardial_counts:Myocardial_infarction|bassez_cellsubtype:Bassez|bassez_h5ad_metadata:Bassez) keep=1 ;;
      esac
    done
    [[ ${keep} -eq 1 ]] && FILTERED_STEPS+=("${step}")
  done
  SELECTED_STEPS=("${FILTERED_STEPS[@]}")
  if [[ " ${DATASET_NAMES[*]} " == *" CombinedPBMC "* ]]; then
    case " ${SELECTED_STEPS[*]} " in *" gongsharma_cap "*) ;; *) SELECTED_STEPS=(gongsharma_cap "${SELECTED_STEPS[@]}") ;; esac
  fi
  if [[ ${#SELECTED_STEPS[@]} -eq 0 ]]; then
    echo "ERROR: selected datasets have no Stage 2 preprocessing hook." >&2
    exit 1
  fi
fi
if [[ ${alzheimer_dataset_requested} -eq 0 && ${kidney_dataset_requested} -eq 0 &&
      " ${SELECTED_STEPS[*]} " == *" combinedpbmc "* ]]; then
  case " ${SELECTED_STEPS[*]} " in
    *" gongsharma_cap "*) ;;
    *) SELECTED_STEPS=(gongsharma_cap "${SELECTED_STEPS[@]}") ;;
  esac
fi
ORDERED_STEPS=()
if [[ ${alzheimer_dataset_requested} -eq 1 ]]; then
  ORDERED_STEPS=("${ALZHEIMER_STEP}")
elif [[ ${kidney_dataset_requested} -eq 1 ]]; then
  ORDERED_STEPS=("${KIDNEY_GTF_STEP}")
elif [[ ${bassez_metadata_requested} -eq 1 ]]; then
  ORDERED_STEPS=("${BASSEZ_METADATA_STEP}")
else
  for known_step in "${ALL_STEPS[@]}"; do
    for selected_step in "${SELECTED_STEPS[@]}"; do
      [[ "${selected_step}" == "${known_step}" ]] && ORDERED_STEPS+=("${known_step}")
    done
  done
fi
SELECTED_STEPS=("${ORDERED_STEPS[@]}")

if [[ "${ECODA_SOURCE_SNAPSHOT_REQUIRED:-0}" != "1" ||
      "${ECODA_SOURCE_ROOT:-}" != /* ||
      "${ECODA_SOURCE_MANIFEST:-}" != /* ||
      "${ECODA_RUNTIME_IMAGE:-}" != /* ||
      "${ECODA_RUNTIME_MANIFEST:-}" != /* ||
      -z "${ECODA_RUN_ID:-}" ]]; then
  stage2_abort "legacy_source_unpinned"
fi
RUN_ID="${ECODA_RUN_ID}"
ecoda_validate_run_id "${RUN_ID}" || stage2_abort "invalid Stage 2 run ID"
SOURCE_ROOT="${ECODA_SOURCE_ROOT}"
SOURCE_MANIFEST_ORIGINAL="${ECODA_SOURCE_MANIFEST}"
RUNTIME_IDENTITY=""
export ECODA_RUNTIME_MODE=apptainer
export ECODA_RUNTIME_PROFILE=stage2
ecoda_init_run stage2 "${RUN_ID}" >/dev/null ||
  stage2_abort "Stage 2 run root already exists or could not be initialized"
export ECODA_RUN_ID="${RUN_ID}" ECODA_RUN_ROOT="${ECODA_RUN_ROOT}"
SOURCE_MANIFEST_RUN="${ECODA_RUN_ROOT}/manifests/source.manifest"
RUNTIME_IDENTITY="${ECODA_RUN_ROOT}/manifests/runtime.identity"
ecoda_atomic_copy "${SOURCE_MANIFEST_ORIGINAL}" "${SOURCE_MANIFEST_RUN}" ||
  stage2_abort "failed to copy immutable Stage 2 source manifest"
manifest_source_root="$(_ecoda_runtime_require_manifest_value "${SOURCE_MANIFEST_RUN}" SOURCE_ROOT)" ||
  stage2_abort "Stage 2 source manifest is malformed"
[[ "${manifest_source_root}" == "${SOURCE_ROOT}" ]] ||
  stage2_abort "Stage 2 source manifest does not match executor source root"
LOGS_DIR="${ECODA_LOGS_DIR:-${ECODA_RUN_ROOT}/logs}"
export LOGS_DIR ECODA_LOGS_DIR="${LOGS_DIR}"
mkdir -p "${LOGS_DIR}" || stage2_abort "failed to create Stage 2 log directory"
export ECODA_RUNTIME_PROFILE=stage2
ecoda_runtime_validate_submission apptainer ||
  stage2_abort "Stage 2 immutable runtime validation failed"
[[ -f "${RUNTIME_IDENTITY}" && ! -L "${RUNTIME_IDENTITY}" ]] ||
  stage2_abort "Stage 2 runtime.identity was not written atomically"
stage2_record_identity_metadata ||
  stage2_abort "failed to record Stage 2 source/runtime identity"
if [[ ${bassez_metadata_requested} -eq 1 ]]; then
  stage2_source_bassez_helper && stage2_bassez_metadata_bind "${BASSEZ_REFERENCE}" "${DERIVATIVE_RELEASE}" ||
    stage2_abort "failed to bind the explicit Bassez metadata input and derivative roots"
fi
RUNTIME_EXPORT="$(ecoda_runtime_export_csv stage2 0)" ||
  stage2_abort "Stage 2 runtime export construction failed"
RUNTIME_EXPORT="${RUNTIME_EXPORT},ECODA_RUNTIME_IDENTITY=${RUNTIME_IDENTITY},ECODA_RUN_ROOT=${ECODA_RUN_ROOT},ECODA_SOURCE_MANIFEST_RUN=${SOURCE_MANIFEST_RUN},ECODA_HOST_ENV_PREFIX=${ECODA_HOST_ENV_PREFIX:-},ECODA_AUX_ROOT=${ECODA_AUX_ROOT:-${SOURCE_ROOT%/}/aux},ECODA_LOGS_DIR=${LOGS_DIR},ECODA_SCRATCH_ROOT=${ECODA_SCRATCH_ROOT:-${HPC_SCRATCH_DIR}}"
MANIFEST="${ECODA_RUN_ROOT}/manifests/steps.tsv"
JOB_FILE="${ECODA_RUN_ROOT}/manifests/jobs.tsv"
MANIFEST_TMP="${MANIFEST}.build.$$"
JOB_FILE_TMP="${JOB_FILE}.build.$$"
: > "${MANIFEST_TMP}"
: > "${JOB_FILE_TMP}"

PENDING_STEPS=()
OWNER_DIRS=()
ecoda_owner_clear_tracked
for step in "${SELECTED_STEPS[@]}"; do
  step_row="$(stage2_step_config "${step}")" ||
    stage2_abort "missing Stage 2 step table row: ${step}"
  IFS='|' read -r row_step row_job row_time row_cpus row_memory row_executor \
    row_worker row_outputs row_dependency <<< "${step_row}"
  [[ "${row_step}" == "${step}" && -n "${row_outputs}" ]] ||
    stage2_abort "malformed Stage 2 step table row: ${step}"
  script="$(step_script "${step}")"
  [[ -f "${script}" ]] || stage2_abort "missing generic worker boundary: ${script}"
  outputs="${row_outputs}"
  old_ifs="${IFS}"
  IFS=';'
  read -r -a output_paths <<< "${outputs}"
  IFS="${old_ifs}"
  valid=1
  for path in "${output_paths[@]}"; do
    if [[ "${step}" == "${ALZHEIMER_STEP}" ]] &&
       ! stage2_alzheimer_destination_safe "${path}"; then
      stage2_abort "Alzheimer donor-assay output aliases or redirects to the raw input: ${path}"
    fi
    if [[ "${step}" == "${KIDNEY_GTF_STEP}" ]] &&
       ! stage2_kidney_gtf_destination_safe "${path}"; then
      stage2_abort "Kidney KPMP GTF filter output aliases or redirects to the raw input: ${path}"
    fi
    if [[ ${FORCE_ARG} -eq 1 ]] || ! ecoda_validate_checksum "${path}" ||
       ! stage2_semantic_output_valid "${step}" "${path}"; then
      valid=0
    fi
  done
  if [[ ${FORCE_ARG} -eq 0 && ${valid} -eq 1 ]]; then
    printf '%s\t%s\t%s\t%s\t-\n' "${step}" "${script}" "${outputs}" \
      "${row_dependency}" >> "${MANIFEST_TMP}"
    echo "Skipping validated Stage 2 step ${step}."
    continue
  fi
  set +e
  owner_dir="$(ecoda_owner_acquire stage2 "${step}" "${RUN_ID}" "${FORCE_ARG}" 0)"
  owner_rc=$?
  set -e
  if [[ ${owner_rc} -ne 0 ]]; then
    [[ ${owner_rc} -eq 2 ]] && echo "ERROR: valid terminal owner exists for ${step}; selected artifact unexpectedly passed ownership gate." >&2
    stage2_abort "ownership conflict for ${step}"
  fi
  ecoda_owner_track "${owner_dir}" || stage2_abort "failed to track Stage 2 owner for ${step}"
  if [[ ${FORCE_ARG} -eq 1 ]]; then
    for path in "${output_paths[@]}"; do
      ecoda_invalidate_artifact "${path}" ||
        stage2_abort "failed to invalidate Stage 2 artifact: ${path}"
    done
  fi
  printf '%s\t%s\t%s\t%s\t%s\n' "${step}" "${script}" "${outputs}" \
    "${row_dependency}" "${owner_dir}" >> "${MANIFEST_TMP}"
  PENDING_STEPS+=("${step}")
  OWNER_DIRS+=("${owner_dir}")
done
if ! ecoda_atomic_install_manifest "${MANIFEST_TMP}" "${MANIFEST}" 5; then
  stage2_abort "failed to install Stage 2 manifest atomically"
fi
rm -f "${MANIFEST_TMP}"
ecoda_write_checksum "${MANIFEST}" ||
  stage2_abort "failed to checksum Stage 2 steps manifest"
OWNERSHIP_MANIFEST="${ECODA_RUN_ROOT}/manifests/ownership.tsv"
OWNERSHIP_TMP="${OWNERSHIP_MANIFEST}.build.$$"
: > "${OWNERSHIP_TMP}"
while IFS=$'\t' read -r ownership_step ownership_script ownership_outputs ownership_dependency ownership_owner; do
  [[ "${ownership_owner}" != "-" ]] || continue
  printf '%s\t%s\t%s\t%s\t%s\n' \
    "${ownership_step}" "${ownership_script}" "${ownership_outputs}" \
    "${ownership_dependency}" "${ownership_owner}" >> "${OWNERSHIP_TMP}"
done < "${MANIFEST}"
if [[ ${#PENDING_STEPS[@]} -gt 0 ]]; then
  ecoda_atomic_install_manifest "${OWNERSHIP_TMP}" "${OWNERSHIP_MANIFEST}" 5 ||
    stage2_abort "failed to install Stage 2 ownership manifest"
else
  ecoda_atomic_write "${OWNERSHIP_MANIFEST}" "" ||
    stage2_abort "failed to create empty Stage 2 ownership manifest"
fi
rm -f "${OWNERSHIP_TMP}"


if [[ ${#PENDING_STEPS[@]} -eq 0 ]]; then
  ecoda_atomic_write "${JOB_FILE}" "" || stage2_abort "failed to create empty Stage 2 jobs manifest"
  ecoda_atomic_write "${ECODA_RUN_ROOT}/manifests/scheduler_ids.tsv" "" ||
    stage2_abort "failed to create empty Stage 2 scheduler manifest"
  ecoda_atomic_write "${ECODA_RUN_ROOT}/status/noop" \
    "NOOP_VALIDATED=1\nRUN_ID=${RUN_ID}\n" ||
    stage2_abort "failed to write Stage 2 validator-only report"
  ecoda_set_run_state NOOP_VALIDATED "all selected Stage 2 artifacts already validated" ||
    stage2_abort "failed to write Stage 2 NOOP_VALIDATED state"
  echo "NOOP_VALIDATED=${RUN_ID}"
  echo "STAGE2_RUN_ID=${RUN_ID}"
  exit 0
fi
ecoda_validate_output_ownership stage2 "${OWNERSHIP_MANIFEST}" "${RUN_ID}" 1 ||
  stage2_abort "Stage 2 output ownership validation failed before worker submission"

# Submit independent workers immediately. Dependencies come from the step
# table and do not serialize unrelated workers.
for step in "${PENDING_STEPS[@]}"; do
  step_row="$(stage2_step_config "${step}")" ||
    stage2_abort "missing Stage 2 step table row: ${step}"
  IFS='|' read -r row_step row_job row_time row_cpus row_memory row_executor \
    row_worker row_outputs row_dependency <<< "${step_row}"
  [[ "${row_step}" == "${step}" ]] ||
    stage2_abort "malformed Stage 2 step table row: ${step}"
  worker_memory="${row_memory}"
  if [[ ${MEMORY_SET} -eq 1 ]]; then worker_memory="${MEMORY}"; fi
  SBATCH_ARGS=(--parsable --job-name="${row_job}" --time="${row_time}" \
    --nodes=1 --ntasks=1 --cpus-per-task="${row_cpus}" \
    --partition="${PARTITION}" --mem="${worker_memory}" \
    --output="${LOGS_DIR}/stage2_${step}_%j.log" \
    --error="${LOGS_DIR}/stage2_${step}_%j.err" \
    --mail-type=END,FAIL --mail-user="${USER_EMAIL}" \
    --export="ALL,STAGE2_RUN_ROOT=${ECODA_RUN_ROOT},FORCE_PREPROCESS=${FORCE_ARG},${RUNTIME_EXPORT}")
  if [[ "${row_dependency}" != "-" ]]; then
    dependency_job=""
    while IFS=$'\t' read -r dependency_step dependency_job_id; do
      if [[ "${dependency_step}" == "${row_dependency}" ]]; then
        dependency_job="${dependency_job_id}"
        break
      fi
    done < "${JOB_FILE_TMP}"
    if [[ -n "${dependency_job}" ]]; then
      SBATCH_ARGS+=(--dependency="afterok:${dependency_job}")
    else
      dependency_owner="$(awk -F '\t' -v wanted="${row_dependency}" \
        '$1 == wanted {print $5}' "${MANIFEST_TMP}")"
      [[ "${dependency_owner}" == "-" ]] ||
        stage2_abort "pending Stage 2 dependency was not submitted: ${step}"
    fi
  fi
  script="$(step_script "${step}")"
  script="$(ecoda_require_source_script_path "${script}" "${SOURCE_ROOT}")" ||
    stage2_abort "Stage 2 worker script escaped immutable source root: ${step}"
  set +e
  job_output="$(sbatch "${SBATCH_ARGS[@]}" "${script}" --step "${step}")"
  submit_rc=$?
  set -e
  if [[ ${submit_rc} -ne 0 ]]; then
    stage2_abort "sbatch rejected Stage 2 step ${step}"
  fi
  job_id="${job_output%%;*}"
  [[ "${job_id}" =~ ^[0-9]+$ ]] || stage2_abort "invalid sbatch id for ${step}: ${job_id}"
  printf '%s\t%s\n' "${step}" "${job_id}" >> "${JOB_FILE_TMP}"
  if ! ecoda_atomic_install_manifest "${JOB_FILE_TMP}" "${JOB_FILE}" 2; then
    stage2_abort "failed to install Stage 2 scheduler manifest after ${step}"
  fi
  echo "STAGE2_STEP_JOB_ID=${step}:${job_id}"
done
rm -f "${JOB_FILE_TMP}"
SCHEDULER_IDS_FILE="${ECODA_RUN_ROOT}/manifests/scheduler_ids.tsv"
SCHEDULER_IDS_TMP="${SCHEDULER_IDS_FILE}.build.$$"
: > "${SCHEDULER_IDS_TMP}"
while IFS=$'\t' read -r step scheduler_id; do
  [[ -n "${step}" && "${scheduler_id}" =~ ^[0-9]+$ ]] ||
    stage2_abort "invalid Stage 2 scheduler manifest row"
  printf 'ARRAY\t%s\n' "${scheduler_id}" >> "${SCHEDULER_IDS_TMP}"
done < "${JOB_FILE}"
if ! ecoda_atomic_install_manifest "${SCHEDULER_IDS_TMP}" "${SCHEDULER_IDS_FILE}" 2; then
  stage2_abort "failed to persist Stage 2 array scheduler IDs"
fi
ecoda_validate_output_ownership stage2 "${OWNERSHIP_MANIFEST}" "${RUN_ID}" 1 ||
  stage2_abort "Stage 2 output ownership validation failed before watchdog submission"
rm -f "${SCHEDULER_IDS_TMP}"
JOB_IDS="$(cut -f2 "${JOB_FILE}" | paste -sd: -)"
set +e
watchdog_script="${SCRIPT_DIR}/stage2_watchdog.sh"
watchdog_script="$(ecoda_require_source_script_path "${watchdog_script}" "${SOURCE_ROOT}")" || {
  set -e
  stage2_abort "Stage 2 watchdog script escaped immutable source root"
}
# The watchdog deserializes the full Joanito RDS for mandatory semantic validation.
watchdog_output="$(sbatch --parsable --wait --dependency="afterany:${JOB_IDS}" \
  --partition="${PARTITION}" --ntasks=1 --cpus-per-task=1 --mem="${STAGE2_WATCHDOG_MEM:-64G}" \
  --time="${STAGE2_WATCHDOG_TIME_LIMIT:-12:00:00}" \
  --output="${LOGS_DIR}/stage2_watchdog_%j.log" \
  --error="${LOGS_DIR}/stage2_watchdog_%j.err" --mail-user="${USER_EMAIL}" \
  --export="ALL,STAGE2_RUN_ROOT=${ECODA_RUN_ROOT},STAGE2_FORCE=${FORCE_ARG},${RUNTIME_EXPORT}" \
  "${watchdog_script}" "${RUN_ID}" "${MANIFEST}" "${JOB_FILE}" \
  "${MEMORY:-TABLE}" "${MAX_MEMORY}" "${PARTITION}" "${THROTTLE}")"
watchdog_rc=$?
set -e
WATCHDOG_ID="${watchdog_output%%;*}"
[[ "${WATCHDOG_ID}" =~ ^[0-9]+$ ]] || stage2_abort "invalid Stage 2 watchdog id: ${WATCHDOG_ID}"
echo "STAGE2_RUN_ID=${RUN_ID}"
echo "STAGE2_WATCHDOG_JOB_ID=${WATCHDOG_ID}"
SCHEDULER_IDS_TMP="${SCHEDULER_IDS_FILE}.watchdog.build.$$"
cp "${SCHEDULER_IDS_FILE}" "${SCHEDULER_IDS_TMP}" ||
  stage2_abort "failed to copy Stage 2 scheduler manifest"
SCHEDULER_ID_SEEN=""
while IFS=$'\t' read -r scheduler_kind scheduler_id; do
  SCHEDULER_ID_SEEN="${SCHEDULER_ID_SEEN} ${scheduler_id}"
done < "${SCHEDULER_IDS_FILE}"
printf 'WATCHDOG\t%s\n' "${WATCHDOG_ID}" >> "${SCHEDULER_IDS_TMP}"
SCHEDULER_ID_SEEN="${SCHEDULER_ID_SEEN} ${WATCHDOG_ID}"
if [[ -s "${ECODA_RUN_ROOT}/status/watchdog" ]]; then
  while IFS= read -r status_line; do
    case "${status_line}" in
      SCHEDULER_ID=*)
        scheduler_id="${status_line#*=}"
        [[ "${scheduler_id}" =~ ^[0-9]+$ ]] ||
          stage2_abort "invalid Stage 2 watchdog scheduler ID"
        case " ${SCHEDULER_ID_SEEN} " in
          *" ${scheduler_id} "*) ;;
          *)
            printf 'STATUS\t%s\n' "${scheduler_id}" >> "${SCHEDULER_IDS_TMP}"
            SCHEDULER_ID_SEEN="${SCHEDULER_ID_SEEN} ${scheduler_id}"
            ;;
        esac
        ;;
    esac
  done < "${ECODA_RUN_ROOT}/status/watchdog"
fi
if ! ecoda_atomic_install_manifest "${SCHEDULER_IDS_TMP}" "${SCHEDULER_IDS_FILE}" 2; then
  stage2_abort "failed to install Stage 2 scheduler ID manifest atomically"
fi
rm -f "${SCHEDULER_IDS_TMP}"
if [[ ${watchdog_rc} -ne 0 ]]; then
  stage2_abort "Stage 2 watchdog submission or execution failed"
fi
if [[ "${STAGE2_SUBMITTER_TEST:-0}" == "1" ]]; then
  ecoda_set_run_state OK "submitter test mode; scheduler calls validated" ||
    stage2_abort "failed to write Stage 2 terminal OK state"
  exit 0
fi
if [[ ! -s "${ECODA_RUN_ROOT}/status/watchdog" ]] ||
   ! grep -q '^STATE=OK$' "${ECODA_RUN_ROOT}/status/watchdog"; then
  stage2_abort "Stage 2 watchdog did not report OK"
fi
while IFS= read -r status_line; do
  case "${status_line}" in
    SCHEDULER_ID=*)
      printf 'STAGE2_SCHEDULER_ID=%s:%s\n' "${RUN_ID}" "${status_line#*=}"
      ;;
  esac
done < "${ECODA_RUN_ROOT}/status/watchdog"
printf 'STAGE2_SCHEDULER_ID=%s:%s\n' "${RUN_ID}" "${WATCHDOG_ID}"
COMPLETE_SCHEDULER_TMP="${SCHEDULER_IDS_FILE}.complete.build.$$"
cp "${SCHEDULER_IDS_FILE}" "${COMPLETE_SCHEDULER_TMP}" ||
  stage2_abort "failed to copy complete Stage 2 scheduler manifest"
SCHEDULER_ID_SEEN=""
while IFS=$'\t' read -r scheduler_kind scheduler_id; do
  SCHEDULER_ID_SEEN="${SCHEDULER_ID_SEEN} ${scheduler_id}"
done < "${SCHEDULER_IDS_FILE}"
while IFS= read -r status_line; do
  case "${status_line}" in
    SCHEDULER_ID=*)
      scheduler_id="${status_line#*=}"
      case " ${SCHEDULER_ID_SEEN} " in
        *" ${scheduler_id} "*) ;;
        *)
          printf 'STATUS\t%s\n' "${scheduler_id}" >> "${COMPLETE_SCHEDULER_TMP}"
          SCHEDULER_ID_SEEN="${SCHEDULER_ID_SEEN} ${scheduler_id}"
          ;;
      esac
      ;;
  esac
done < "${ECODA_RUN_ROOT}/status/watchdog"
if ! ecoda_atomic_install_manifest "${COMPLETE_SCHEDULER_TMP}" "${SCHEDULER_IDS_FILE}" 2; then
  stage2_abort "failed to install complete Stage 2 scheduler ID manifest"
fi
rm -f "${COMPLETE_SCHEDULER_TMP}"
if [[ ${bassez_metadata_requested} -eq 1 ]]; then
  stage2_bassez_metadata_publish || stage2_abort "Stage 2 Bassez login-node publication failed"
fi
ecoda_set_run_state OK "Stage 2 watchdog completed and scheduler manifest is complete" ||
  stage2_abort "failed to write Stage 2 terminal OK state"
