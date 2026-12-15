#!/usr/bin/env bash
# Run the pipeline on Azure Batch, up to and including imputation (the scaling and format benchmarks time the
# laptop and stay local). Nextflow runs on this machine; every task runs on the Batch pool.
#
#   cloud/azure/run.sh test    the tiny synthetic data set (tests/data): checks the whole cloud set-up cheaply
#   cloud/azure/run.sh full    the real data (raw inputs uploaded from data/raw first)
#
# Further arguments go to nextflow run (for example -resume). Before launching it pushes the project's images to
# the registry and uploads any raw input not already in Blob storage. Afterwards it downloads the release and
# imputation manifests and compares their checksums with the local run's (full only).
set -euo pipefail
cd "$(dirname "$0")/../.."
source cloud/azure/settings.sh
[ -f "$STATE" ] || { echo "no $STATE: run cloud/azure/setup.sh first" >&2; exit 1; }
source "$STATE"
what=${1:-}; shift || true
case $what in
    test) profile=test,azurebatch; data=() ;;
    full) profile=azurebatch;      data=(--raw_dir "az://$AZ_CONTAINER/raw") ;;
    *)    echo "usage: $0 test|full [nextflow options]" >&2; exit 1 ;;
esac

# credentials for this process only, read from the Azure CLI's sign-in
export AZURE_STORAGE_ACCOUNT_NAME=$AZ_STORAGE
AZURE_STORAGE_ACCOUNT_KEY=$(az storage account keys list -n "$AZ_STORAGE" -g "$AZ_GROUP" --query "[0].value" -o tsv)
export AZURE_STORAGE_ACCOUNT_KEY
export AZURE_BATCH_ACCOUNT_NAME=$AZ_BATCH
AZURE_BATCH_ACCOUNT_KEY=$(az batch account keys list -n "$AZ_BATCH" -g "$AZ_GROUP" --query primary -o tsv)
export AZURE_BATCH_ACCOUNT_KEY
AZ_REGISTRY_SERVER=$(az acr show -n "$AZ_ACR" --query loginServer -o tsv)
export AZ_REGISTRY_SERVER
AZURE_REGISTRY_USER_NAME=$(az acr credential show -n "$AZ_ACR" --query username -o tsv)
AZURE_REGISTRY_PASSWORD=$(az acr credential show -n "$AZ_ACR" --query "passwords[0].value" -o tsv)
export AZURE_REGISTRY_USER_NAME AZURE_REGISTRY_PASSWORD
blob=(--account-name "$AZ_STORAGE" --account-key "$AZURE_STORAGE_ACCOUNT_KEY" -c "$AZ_CONTAINER")

echo "pushing the project's images to $AZ_REGISTRY_SERVER"
az acr login -n "$AZ_ACR" >/dev/null
sed -n "s/^params\.img_[a-z]* = '\(.*\)'$/\1/p" conf/image.config | while read -r img; do
    docker tag "$img" "$AZ_REGISTRY_SERVER/$img"
    docker push -q "$AZ_REGISTRY_SERVER/$img" >/dev/null
    echo "  $img"
done

if [ "$what" = full ]; then
    echo "uploading raw inputs missing from az://$AZ_CONTAINER/raw"
    remote=$(az storage blob list "${blob[@]}" --prefix raw/ --num-results '*' \
             --query "[].[name, properties.contentLength]" -o tsv | sort)
    (cd data/raw && find . -type f -printf 'raw/%P\t%s\n' | sort) \
    | comm -13 <(printf '%s\n' "$remote") - | cut -f1 | while read -r name; do
        echo "  $name"
        az storage blob upload "${blob[@]}" -n "$name" -f "data/raw/${name#raw/}" --overwrite true \
            --max-connections 8 --no-progress -o none
    done
fi

# keep Windows awake while Nextflow runs here (WSL only)
if command -v powershell.exe >/dev/null; then
    ps=$(cat <<'PS'
$s='[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint f);'; $t=Add-Type -MemberDefinition $s -Name K -Namespace W -PassThru; [void]$t::SetThreadExecutionState([uint32]2147483649); Start-Sleep -Seconds 36000
PS
)
    powershell.exe -NoProfile -EncodedCommand "$(printf '%s' "$ps" | iconv -f UTF-8 -t UTF-16LE | base64 -w0)" \
        >/dev/null 2>&1 &
    keepawake=$!
    trap 'kill $keepawake 2>/dev/null || true' EXIT
fi

stamp=$(date +%Y%m%d_%H%M%S)
local_dir=results_azure/$what
mkdir -p "$local_dir"
echo "launching Nextflow; log: $local_dir/run_$stamp.log"
NXF_VER=$NXF_VERSION_PINNED NXF_ANSI_LOG=false nextflow run . -profile "$profile" \
    -w "az://$AZ_CONTAINER/$what/work" --outdir "az://$AZ_CONTAINER/$what/results" \
    --stop_after impute --run_stamp "$stamp" --az_local_dir "$local_dir" \
    --az_vm_type "$AZ_VM_TYPE" --az_vm_cpus "$AZ_VM_CPUS" --az_max_nodes "$AZ_MAX_NODES" \
    "${data[@]}" "$@" 2>&1 | tee "$local_dir/run_$stamp.log"

if [ "$what" = full ]; then
    echo "comparing the cloud run's release and imputation checksums with the local run's"
    for m in release/r1 release/r2 imputation/imputed_r2; do
        mkdir -p "$local_dir/manifests/$m"
        az storage blob download "${blob[@]}" -n "full/results/$m/manifest.tsv" \
            -f "$local_dir/manifests/$m/manifest.tsv" --overwrite true --no-progress -o none
        if cmp -s "$local_dir/manifests/$m/manifest.tsv" "results/$m/manifest.tsv"; then
            echo "  $m: every file byte-identical to the local run"
        else
            echo "  $m: differs from the local run (see $local_dir/manifests/$m/manifest.tsv)"
        fi
    done
fi
