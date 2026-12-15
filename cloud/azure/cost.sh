#!/usr/bin/env bash
# The actual cost of everything in the project's resource group, from Azure Cost Management, by service, between two
# dates (default: the first of this month to today). Cost data arrive 8-24 hours after use, so run it a day after
# the run; it still works after teardown. Writes results/cloud/azure_cost.json.
#
#   cloud/azure/cost.sh [FROM_DATE [TO_DATE]]     dates as YYYY-MM-DD
set -euo pipefail
cd "$(dirname "$0")/../.."
source cloud/azure/settings.sh
from=${1:-$(date +%Y-%m-01)}
to=${2:-$(date +%Y-%m-%d)}
sub=$(az account show --query id -o tsv)
body=$(python3 - "$from" "$to" "$AZ_GROUP" <<'PY'
import json, sys
start, end, group = sys.argv[1:]
print(json.dumps({
    "type": "ActualCost", "timeframe": "Custom",
    "timePeriod": {"from": f"{start}T00:00:00Z", "to": f"{end}T23:59:59Z"},
    "dataset": {"granularity": "None",
                "aggregation": {"cost": {"name": "Cost", "function": "Sum"}},
                "grouping": [{"type": "Dimension", "name": "MeterCategory"}],
                "filter": {"dimensions": {"name": "ResourceGroupName", "operator": "In",
                                          "values": [group, group.lower()]}}}}))
PY
)
mkdir -p results/cloud
az rest --method post --body "$body" \
    --url "https://management.azure.com/subscriptions/$sub/providers/Microsoft.CostManagement/query?api-version=2023-03-01" \
| python3 -c "
import json, sys
r = json.load(sys.stdin)['properties']
cols = [c['name'] for c in r['columns']]
rows = [dict(zip(cols, row)) for row in r['rows']]
out = {'resource_group': '$AZ_GROUP', 'from': '$from', 'to': '$to',
       'currency': rows[0]['Currency'] if rows else None,
       'by_service': {row['MeterCategory']: round(row['Cost'], 4) for row in rows},
       'total': round(sum(row['Cost'] for row in rows), 4)}
open('results/cloud/azure_cost.json', 'w').write(json.dumps(out, indent=1) + '\n')
print(json.dumps(out, indent=1))
"
