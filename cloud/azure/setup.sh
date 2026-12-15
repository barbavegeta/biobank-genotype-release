#!/usr/bin/env bash
# Create the Azure resources the azurebatch profile uses, all in one resource group:
#   a storage account with one blob container (raw inputs, work files, results),
#   a container registry for the project's own images,
#   a Batch account (no VMs: Nextflow creates the pool when a run starts and deletes it when the run ends),
#   a monthly cost budget on the resource group that emails alerts.
# It lists what it will create and asks before creating anything, then compares the Batch account's core quota with
# what the run needs. Needs the Azure CLI, signed in (az login --use-device-code).
set -euo pipefail
cd "$(dirname "$0")/../.."
source cloud/azure/settings.sh

az account show --query "{subscription:name, id:id, signedInAs:user.name}" -o table
if [ ! -f "$STATE" ]; then
    suffix=$(python3 -c 'import secrets; print(secrets.token_hex(3))')
    mkdir -p "$(dirname "$STATE")"
    (umask 077; printf 'AZ_STORAGE=bbr%s\nAZ_BATCH=bbr%s\nAZ_ACR=bbr%s\n' "$suffix" "$suffix" "$suffix" > "$STATE")
fi
source "$STATE"
email=${BUDGET_EMAIL:-$(az account show --query user.name -o tsv)}

cat <<EOF

In region $AZ_LOCATION, resource group $AZ_GROUP (tag $AZ_TAG), this creates:
  storage account     $AZ_STORAGE (Standard_LRS, no public access), blob container $AZ_CONTAINER
  container registry  $AZ_ACR (Basic)
  Batch account       $AZ_BATCH (no VMs until a run starts)
  budget              $AZ_BUDGET_USD USD a month on the resource group; alerts at 25%, 50% and 100% of actual
                      cost and 100% of forecast cost, emailed to $email
EOF
read -r -p "Type yes to create them: " answer
[ "$answer" = yes ] || { echo "nothing created"; exit 1; }

for ns in Microsoft.Batch Microsoft.Storage Microsoft.ContainerRegistry; do
    az provider register --namespace "$ns" --wait
done
az group create -n "$AZ_GROUP" -l "$AZ_LOCATION" --tags "$AZ_TAG" -o none
az storage account create -n "$AZ_STORAGE" -g "$AZ_GROUP" -l "$AZ_LOCATION" --tags "$AZ_TAG" \
    --sku Standard_LRS --kind StorageV2 --min-tls-version TLS1_2 --allow-blob-public-access false -o none
key=$(az storage account keys list -n "$AZ_STORAGE" -g "$AZ_GROUP" --query "[0].value" -o tsv)
az storage container create -n "$AZ_CONTAINER" --account-name "$AZ_STORAGE" --account-key "$key" -o none
az acr create -n "$AZ_ACR" -g "$AZ_GROUP" -l "$AZ_LOCATION" --tags "$AZ_TAG" --sku Basic --admin-enabled true -o none
az batch account create -n "$AZ_BATCH" -g "$AZ_GROUP" -l "$AZ_LOCATION" --tags "$AZ_TAG" \
    --storage-account "$AZ_STORAGE" -o none

sub=$(az account show --query id -o tsv)
budget=$(python3 - "$AZ_BUDGET_USD" "$email" "$(date +%Y-%m-01)" <<'PY'
import json, sys
amount, email, start = sys.argv[1:]
def alert(threshold, kind):
    return {"enabled": True, "operator": "GreaterThan", "threshold": threshold,
            "thresholdType": kind, "contactEmails": [email]}
print(json.dumps({"properties": {
    "category": "Cost", "amount": float(amount), "timeGrain": "Monthly",
    "timePeriod": {"startDate": f"{start}T00:00:00Z"},
    "notifications": {"actual_25": alert(25, "Actual"), "actual_50": alert(50, "Actual"),
                      "actual_100": alert(100, "Actual"), "forecast_100": alert(100, "Forecasted")}}}))
PY
)
az rest --method put -o none --body "$budget" \
    --url "https://management.azure.com/subscriptions/$sub/resourceGroups/$AZ_GROUP/providers/Microsoft.Consumption/budgets/biobank-cap?api-version=2023-05-01"

echo
echo "Created. Batch core quota (dedicated vCPUs):"
az batch account show -n "$AZ_BATCH" -g "$AZ_GROUP" -o json --query "{
    total: dedicatedCoreQuota,
    family: dedicatedCoreQuotaPerVmFamily[?name=='$AZ_VM_FAMILY'] | [0].coreQuota,
    familyQuotaEnforced: dedicatedCoreQuotaPerVmFamilyEnforced}" | tee /dev/stderr \
| python3 -c "
import json, sys
q = json.load(sys.stdin); need = $AZ_VM_CPUS * $AZ_MAX_NODES; one = $AZ_VM_CPUS
have = min(q['total'] or 0, q['family'] or 0) if q['familyQuotaEnforced'] else (q['total'] or 0)
print(f'need {need} vCPUs of $AZ_VM_FAMILY for $AZ_MAX_NODES x $AZ_VM_TYPE ({one} for one node); the account allows {have}.')
if have < one:
    print('Not enough for one node. Request more: portal > Batch accounts > $AZ_BATCH > Quotas > Request quota increase.')
elif have < need:
    print('Enough for one node only: set AZ_MAX_NODES=1 in cloud/azure/settings.sh, or request more (Batch account > Quotas).')
else:
    print('Enough.')
"
