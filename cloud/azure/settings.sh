# shellcheck shell=bash disable=SC2034
# Settings shared by the Azure scripts (sourced, not run). Every resource goes into one resource group, so
# teardown.sh can delete them all in one step. Names that must be unique across Azure get a random suffix, made once by
# setup.sh and kept in $STATE, outside the repository; no key or password is ever written there.
AZ_LOCATION=uksouth
AZ_GROUP=rg-biobank-release
AZ_TAG=project=biobank-genotype-release
AZ_CONTAINER=biobank                    # the one blob container: raw/, test/ and full/ (work files and results)
AZ_VM_TYPE=Standard_D16ads_v5           # pool VM: must match a family quota of the Batch account
AZ_VM_FAMILY=standardDADSv5Family       # its quota family, as az batch account show names it
AZ_VM_CPUS=16
AZ_MAX_NODES=2
AZ_BUDGET_USD=30                        # monthly budget on the resource group: email alerts, not a hard stop
NXF_VERSION_PINNED=26.04.6
STATE=${XDG_CONFIG_HOME:-$HOME/.config}/biobank-release/azure.env
