#!/usr/bin/env bash
set -euo pipefail

endpoints=()
inputs=()
outputs=()
add_paragraph_context="0"

while [[ $# -gt 0 ]]; do
    if [[ $# -lt 2 ]]; then
        echo "Missing value for $1" >&2
        exit 2
    fi
    case "$1" in
        --endpoint) endpoints+=("$2") ;;
        --input) inputs+=("$2") ;;
        --output) outputs+=("$2") ;;
        --add-paragraph-context) add_paragraph_context="$2" ;;
        *) echo "Unknown option: $1" >&2; exit 2 ;;
    esac
    shift 2
done

if [[ ${#inputs[@]} -eq 0 || ${#inputs[@]} -ne ${#outputs[@]} || ${#inputs[@]} -ne ${#endpoints[@]} ]]; then
    echo "Matching endpoint/input/output triples are required" >&2
    exit 2
fi
for endpoint in "${endpoints[@]}"; do
    case "$endpoint" in
        annotateDatasetPDF|processDataseerPDF|processDataseerTEI) ;;
        *) echo "Unknown endpoint: $endpoint" >&2; exit 2 ;;
    esac
done

work_dir="$PWD"
datastet_config="$work_dir/datastet-config.yml"
grobid_config="$work_dir/grobid.yaml"
grobid_tmp="$work_dir/grobid-tmp"
mkdir -p "$grobid_tmp"
cp /opt/grobid/datastet/resources/config/config.yml "$datastet_config"
cp /opt/grobid/grobid-home/config/grobid.yaml "$grobid_config"
sed -i "s|tmpPath: \"tmp/\"|tmpPath: \"$grobid_tmp/\"|" "$datastet_config"
sed -i "s|temp: \"tmp\"|temp: \"$grobid_tmp\"|" "$grobid_config"
export GROBID_CONFIG_PATH="$grobid_config"

cd /opt/grobid/datastet
java --add-opens java.base/java.lang=ALL-UNNAMED -Dorg.grobid.config="$grobid_config" -Dorg.grobid.home=/opt/grobid/grobid-home -jar build/libs/datastet-0.8.1-onejar.jar server "$datastet_config" > "$work_dir/datastet-service.log" 2>&1 &
server_pid=$!
cd "$work_dir"
trap 'kill "$server_pid" 2>/dev/null || true; wait "$server_pid" 2>/dev/null || true' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

for _ in $(seq 1 240); do
    if curl -fsS http://localhost:8060/service/isalive >/dev/null 2>&1; then
        break
    fi
    if ! kill -0 "$server_pid" 2>/dev/null; then
        echo "DataStet service exited before becoming ready" >&2
        tail -n 200 datastet-service.log >&2 || true
        exit 1
    fi
    sleep 2
done

if ! curl -fsS http://localhost:8060/service/isalive >/dev/null 2>&1; then
    echo "DataStet service did not become ready" >&2
    tail -n 200 datastet-service.log >&2 || true
    exit 1
fi

# Keep all models loaded while processing the batch, including mixed PDF/TEI
# inputs. Only the PDF annotation endpoint accepts paragraph context.
for index in "${!inputs[@]}"; do
    endpoint="${endpoints[$index]}"
    input="${inputs[$index]}"
    output="${outputs[$index]}"
    curl_args=(
        --fail
        --show-error
        --silent
        --form "input=@\"${input}\""
        --output "$output"
    )
    if [[ "$endpoint" == "annotateDatasetPDF" ]]; then
        curl_args+=(--form-string "addParagraphContext=${add_paragraph_context}")
    fi
    if ! curl "${curl_args[@]}" "http://localhost:8060/service/${endpoint}"; then
        echo "DataStet failed to process input $((index + 1)): $input" >&2
        tail -n 200 datastet-service.log >&2 || true
        exit 1
    fi
    if [[ ! -s "$output" ]]; then
        echo "DataStet returned an empty response for input $((index + 1)): $input" >&2
        tail -n 200 datastet-service.log >&2 || true
        exit 1
    fi
done
