#!/usr/bin/env bash
# Delete every Azure resource of this project: the whole resource group (storage with all inputs, work files and
# results; the container registry; the Batch account with any pool left behind; the budget), then check that nothing
# tagged for the project is left anywhere in the subscription. Asks first. Download anything you want to keep
# before running it: only the local trace, report and manifests under results_azure/ survive.
set -euo pipefail
cd "$(dirname "$0")/../.."
source cloud/azure/settings.sh

if [ "$(az group exists -n "$AZ_GROUP")" = true ]; then
    echo "Resource group $AZ_GROUP holds:"
    az resource list -g "$AZ_GROUP" --query "[].{name:name, type:type}" -o table
    read -r -p "Type yes to delete all of it: " answer
    [ "$answer" = yes ] || { echo "nothing deleted"; exit 1; }
    az group delete -n "$AZ_GROUP" --yes        # waits until Azure reports the deletion complete
fi

echo "checking that nothing is left:"
fail=0
if [ "$(az group exists -n "$AZ_GROUP")" = false ]; then
    echo "  resource group $AZ_GROUP: gone"
else
    echo "  resource group $AZ_GROUP: STILL EXISTS"; fail=1
fi
left=$(az resource list --tag "$AZ_TAG" --query "length(@)" -o tsv)
if [ "$left" = 0 ]; then
    echo "  resources tagged $AZ_TAG anywhere in the subscription: none"
else
    echo "  resources tagged $AZ_TAG: $left LEFT"; az resource list --tag "$AZ_TAG" -o table; fail=1
fi
if [ -f "$STATE" ]; then
    source "$STATE"
    if [ "$(az batch account list --query "[?name=='$AZ_BATCH'] | length(@)" -o tsv)" = 0 ]; then
        echo "  Batch account $AZ_BATCH: gone"
    else
        echo "  Batch account $AZ_BATCH: STILL EXISTS"; fail=1
    fi
fi
[ $fail = 0 ] || { echo "something is still there: check the portal" >&2; exit 1; }
rm -f "$STATE"
echo "Nothing of this project is left billing. Run cloud/azure/cost.sh a day later for the final cost."
