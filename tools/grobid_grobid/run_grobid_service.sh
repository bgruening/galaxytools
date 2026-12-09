#!/usr/bin/env bash
set -euo pipefail

endpoint=""
upload_mode=""
inputs=()
outputs=()
form_fields=()

while [[ $# -gt 0 ]]; do
    if [[ $# -lt 2 ]]; then
        echo "Missing value for $1" >&2
        exit 2
    fi
    case "$1" in
        --endpoint) endpoint="$2" ;;
        --upload-mode) upload_mode="$2" ;;
        --input) inputs+=("$2") ;;
        --output) outputs+=("$2") ;;
        --form) form_fields+=("$2") ;;
        *) echo "Unknown option: $1" >&2; exit 2 ;;
    esac
    shift 2
done

if [[ -z "$endpoint" || ${#inputs[@]} -eq 0 || ${#inputs[@]} -ne ${#outputs[@]} ]]; then
    echo "An endpoint and matching input/output pairs are required" >&2
    exit 2
fi
if [[ "$upload_mode" != "multipart" && "$upload_mode" != "urlencoded" ]]; then
    echo "Upload mode must be multipart or urlencoded" >&2
    exit 2
fi

work_dir="$PWD"
grobid_config="$work_dir/grobid.yaml"
grobid_tmp="$work_dir/grobid-tmp"
mkdir -p "$grobid_tmp"
cp /opt/grobid/grobid-home/config/grobid.yaml "$grobid_config"
# Keep temporary files writable when Galaxy runs the CRF image as a non-root user.
sed -i "s|temp: \"tmp\"|temp: \"$grobid_tmp\"|" "$grobid_config"
export GROBID_CONFIG_PATH="$grobid_config"
export JAVA_OPTS="${JAVA_OPTS:--Xmx4g} -Dorg.grobid.config=$grobid_config -Dorg.grobid.home=/opt/grobid/grobid-home"

cd /opt/grobid
./grobid-service/bin/grobid-service > "$work_dir/grobid-service.log" 2>&1 &
server_pid=$!
cd "$work_dir"
trap 'kill "$server_pid" 2>/dev/null || true; wait "$server_pid" 2>/dev/null || true' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

for _ in $(seq 1 180); do
    if curl -fsS http://localhost:8070/api/isalive >/dev/null 2>&1; then
        break
    fi
    if ! kill -0 "$server_pid" 2>/dev/null; then
        echo "GROBID service exited before becoming ready" >&2
        tail -n 200 grobid-service.log >&2 || true
        exit 1
    fi
    sleep 2
done

if ! curl -fsS http://localhost:8070/api/isalive >/dev/null 2>&1; then
    echo "GROBID service did not become ready" >&2
    tail -n 200 grobid-service.log >&2 || true
    exit 1
fi

curl_args=(
    --fail
    --show-error
    --silent
    --header "Accept: application/xml"
)
for field in "${form_fields[@]}"; do
    if [[ "$upload_mode" == "multipart" ]]; then
        curl_args+=(--form-string "$field")
    else
        curl_args+=(--data-urlencode "$field")
    fi
done

# Reuse one service for the entire batch so its startup and model-loading costs
# are paid only once. Each document still has its own request and TEI output.
for index in "${!inputs[@]}"; do
    input="${inputs[$index]}"
    output="${outputs[$index]}"
    if [[ "$upload_mode" == "multipart" ]]; then
        input_args=(--form "input=@\"${input}\"")
    else
        input_args=(--data-urlencode "input@${input}")
    fi
    if ! curl "${curl_args[@]}" "${input_args[@]}" --output "$output" "http://localhost:8070/api/${endpoint}"; then
        echo "GROBID failed to process input $((index + 1)): $input" >&2
        tail -n 200 grobid-service.log >&2 || true
        exit 1
    fi
    if [[ ! -s "$output" ]]; then
        echo "GROBID returned an empty response for input $((index + 1)): $input" >&2
        tail -n 200 grobid-service.log >&2 || true
        exit 1
    fi
done
