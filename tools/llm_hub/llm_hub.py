import hashlib
import json
import os
import random
import sys
import time

import yaml
from openai import (
    APIConnectionError,
    APITimeoutError,
    BadRequestError,
    InternalServerError,
    NotFoundError,
    OpenAI,
    RateLimitError,
)

context_files = json.loads(sys.argv[1])
question = sys.argv[2]
model = sys.argv[3]
model_type = sys.argv[4]
temperature_arg = sys.argv[5]
temperature = float(temperature_arg) if temperature_arg else None
provider = sys.argv[6]
# Galaxy user id, for request attribution on the proxy. The literal
# "Anonymous" for anonymous sessions, in which case no per-user id is sent.
galaxy_user_id = sys.argv[7] if len(sys.argv) > 7 else ""
if galaxy_user_id == "Anonymous":
    galaxy_user_id = ""
# Galaxy instance URL ($__galaxy_url__), used to namespace the user id below.
galaxy_url = sys.argv[8] if len(sys.argv) > 8 else ""
# Spoken language of the audio for speech to text (ISO 639-1), empty to detect it.
language = sys.argv[9] if len(sys.argv) > 9 else ""
# Speech to text output: text, or srt / vtt subtitles from the model's timestamps.
audio_format = sys.argv[10] if len(sys.argv) > 10 else "text"
# Decision models: JSON file with the questions from the tool form.
questions_file = sys.argv[11] if len(sys.argv) > 11 else ""

litellm_config_file = os.environ.get("LITELLM_CONFIG_FILE")
if not litellm_config_file:
    sys.exit("LITELLM_CONFIG_FILE environment variable is not set.")
with open(litellm_config_file, "r") as f:
    config = yaml.safe_load(f)

servers = config.get("servers", {})
if servers and provider not in servers:
    sys.exit(f"Provider '{provider}' not found in configuration.")

# Select the source: specific provider config if servers exist, otherwise global config (backward compatibility)
source = servers[provider] if servers else config

litellm_api_key = source.get("LITELLM_API_KEY")
litellm_base_url = source.get("LITELLM_BASE_URL")

if not litellm_api_key:
    sys.exit(
        "LiteLLM API key is not configured! Please set LITELLM_API_KEY environment variable."
    )

if not litellm_base_url:
    sys.exit(
        "LiteLLM base URL is not configured! Please set LITELLM_BASE_URL environment variable."
    )

# LLM generation can be slow for large contexts; allow a generous, configurable
# timeout. We disable the SDK's internal retries so the loop below owns backoff
# and logging. Override via LITELLM_REQUEST_TIMEOUT / MAX_RETRIES / MAX_DELAY in
# the config file or environment.
# 1800 s: a large request can wait that long in a busy provider's queue before
# its first token, and giving up earlier throws away its place in the queue.
request_timeout = float(os.environ.get("LITELLM_REQUEST_TIMEOUT", "1800"))

client = OpenAI(
    api_key=litellm_api_key,
    base_url=litellm_base_url,
    timeout=request_timeout,
    max_retries=0,
)


def read_text_file(file_path):
    try:
        with open(file_path, "r", encoding="utf-8") as f:
            return f.read()
    except UnicodeDecodeError:
        try:
            with open(file_path, "r", encoding="latin-1") as f:
                return f.read()
        except Exception:
            sys.exit(f"Could not read file {file_path} as text")


def get_image_mime_type(image_path):
    import mimetypes

    mime_type, _ = mimetypes.guess_type(image_path)
    if mime_type and mime_type.startswith("image/"):
        return mime_type
    if image_path.lower().endswith((".png", ".jpg", ".jpeg", ".gif", ".tiff", ".bmp")):
        ext = image_path.lower().split(".")[-1]
        if ext == "jpg":
            ext = "jpeg"
        return f"image/{ext}"
    return "image/jpeg"


def encode_image_to_base64(image_path):
    import base64

    try:
        with open(image_path, "rb") as image_file:
            base64_image = base64.b64encode(image_file.read()).decode("utf-8")
        mime_type = get_image_mime_type(image_path)
        return f"data:{mime_type};base64,{base64_image}"
    except Exception:
        sys.exit(f"Could not process image file: {image_path}")


valid_model_types = {
    "text": {"text"},
    "image": {"image"},
    "multimodal": {"text", "image"},
    "audio": {"audio"},
    "decision": {"text"},
}

if model_type not in valid_model_types:
    sys.exit(
        f"Invalid model_type '{model_type}'. Must be one of: {', '.join(valid_model_types)}"
    )

contents = []
audio_files = []
for file_path, file_type in context_files:
    if file_type not in valid_model_types[model_type]:
        sys.exit(f"File type '{file_type}' not allowed for model_type '{model_type}'.")
    if file_type == "audio":
        audio_files.append(file_path)
    elif file_type == "image":
        contents.append(
            {
                "type": "image_url",
                "image_url": {"url": encode_image_to_base64(file_path)},
            }
        )
    else:
        contents.append(
            {
                "type": "text",
                "text": f"File: {file_path}\nContent:\n{read_text_file(file_path)}",
            }
        )

if question and "text" in valid_model_types[model_type]:
    contents.append({"type": "text", "text": question})

if model_type == "audio" and len(audio_files) != 1:
    sys.exit("Speech to text takes exactly one audio file.")
if not contents and not audio_files:
    sys.exit("No input content provided.")

messages = [{"role": "user", "content": contents}]


max_retries = int(config.get("MAX_RETRIES", 3))
max_delay = float(config.get("MAX_DELAY", 900))

# Transient errors that are safe to retry: timeouts and connection failures
# (network/proxy hiccups), rate limiting, and upstream 5xx.
retryable_errors = (
    APITimeoutError,
    APIConnectionError,
    RateLimitError,
    InternalServerError,
)

# Do not resend after a timeout (ours, or a gateway's 504) by default: the
# resent request waits in the same queue again, and the provider has already
# spent GPU time on the one we dropped.  Other transient errors keep the full
# max_retries budget.
max_timeout_retries = int(os.environ.get("MAX_TIMEOUT_RETRIES") or config.get("MAX_TIMEOUT_RETRIES", 0))
timeout_attempts = 0

# We send no max_tokens: a fixed cap is dangerous for reasoning models (e.g.
# OpenAI o-series, DeepSeek-R1, GLM thinking models), which spend a large,
# unpredictable token budget on chain-of-thought before emitting any answer, so
# a small cap yields finish_reason='length' with empty content.  Rely on the
# model/proxy default instead; truncation is surfaced explicitly below.


def user_id():
    """The Galaxy user, hashed, for request attribution on the proxy.

    The id is namespaced by the Galaxy instance URL and hashed: the URL keeps
    ids unique when several Galaxy instances share one proxy (e.g.
    usegalaxy.eu), and hashing means no instance-identifying or personal data
    leaves for the provider. Anonymous users (no id) fall back to a
    per-instance shared "anonymous" bucket.
    """
    raw_user = galaxy_user_id or "anonymous"
    return hashlib.sha256(f"{galaxy_url}|{raw_user}".encode()).hexdigest()


def subtitle_time(seconds, separator):
    ms = round(seconds * 1000)
    return f"{ms // 3600000:02d}:{ms // 60000 % 60:02d}:{ms // 1000 % 60:02d}{separator}{ms % 1000:03d}"


def subtitles(segments, kind):
    """SRT or WebVTT cues, one per timestamped segment of the transcript."""
    separator = "," if kind == "srt" else "."
    cues = []
    for number, segment in enumerate(segments, 1):
        times = f"{subtitle_time(segment.start, separator)} --> {subtitle_time(segment.end, separator)}"
        cues.append(f"{number}\n{times}\n{segment.text.strip()}\n" if kind == "srt" else f"{times}\n{segment.text.strip()}\n")
    return ("WEBVTT\n\n" if kind == "vtt" else "") + "\n".join(cues)


def transcribe():
    """Speech to text through the proxy's /audio/transcriptions route.

    Returns (text, finish_reason) like stream_completion. The file is sent
    under its Galaxy link name, whose extension tells the server the format.
    Subtitles are built from the segments of verbose_json, which only some
    models (e.g. Whisper) return.
    """
    params = {"model": model, "extra_body": {"user": user_id()}}
    if language:
        params["language"] = language
    if temperature is not None:
        params["temperature"] = temperature
    if audio_format != "text":
        params["response_format"] = "verbose_json"
    try:
        with open(audio_files[0], "rb") as audio:
            result = client.audio.transcriptions.create(file=audio, **params)
    except BadRequestError as e:
        if audio_format != "text" and "verbose_json" in str(e):
            sys.exit(
                "This model does not return timestamps, so it cannot make subtitles. "
                "Choose plain text, or a model with timestamps such as Whisper."
            )
        raise
    if audio_format == "text":
        return result.text.strip(), "stop"
    if not getattr(result, "segments", None):
        sys.exit("The model returned no timestamped segments, so no subtitles could be made. Choose plain text instead.")
    return subtitles(result.segments, audio_format), "stop"


def decision_questions():
    """The form's questions in the System One shape, keyed by name.

    Choice options are one per line, "label: meaning" (the meaning is
    optional). A score question has two anchors, for 0 and for 1.
    """
    with open(questions_file) as f:
        form = json.load(f)
    questions = {}
    for q in form:
        if q["name"] in questions:
            sys.exit(f"Two questions are named '{q['name']}'. Give each question its own name.")
        question = {"type": q["type"], "instructions": q["instructions"]}
        if q["type"] == "choice":
            lines = [line.strip() for line in q["options"].splitlines() if line.strip()]
            criteria = {}
            for line in lines:
                label, _, meaning = line.partition(":")
                criteria[label.strip()] = meaning.strip() or label.strip()
            if len(criteria) < 2:
                sys.exit(f"The choice question '{q['name']}' needs at least two options, one per line.")
            question["criteria"] = criteria
        elif q["type"] == "score":
            question["criteria"] = [q["low"], q["high"]]
        questions[q["name"]] = question
    return questions


def decide():
    """Answer the questions about the input with a decision model.

    Uses the proxy's System One route (/systemone, LiteLLM 1.104.2 or later).
    Decision models give typed answers with probabilities instead of text.
    Returns (answers as JSON, finish_reason) like stream_completion.
    """
    body = {
        "model": model,
        "state": "\n\n".join(part["text"] for part in contents),
        "questions": decision_questions(),
        "user": user_id(),
    }
    try:
        result = client.post("/systemone", body=body, cast_to=object)
    except NotFoundError:
        sys.exit(
            "This model or proxy does not answer decision questions (the System One route returned 404). "
            "Choose a decision model; the proxy needs LiteLLM 1.104.2 or newer."
        )
    answers = result.get("answers") if isinstance(result, dict) else None
    return (json.dumps(answers, indent=2) if answers else ""), "stop"


def stream_completion():
    """Run one streaming chat completion. Returns (answer_text, finish_reason).

    Streaming keeps the connection alive token-by-token (reasoning models stream
    their chain-of-thought continuously), so request_timeout bounds inter-chunk
    idle rather than total walltime -- the fix for the 600s idle timeout that
    killed long non-streaming jobs.  The answer arrives on `content`;
    `reasoning_content` (chain-of-thought, absent on non-reasoning models) is
    ignored since a Galaxy tool produces a single dataset.
    """
    api_params = {"model": model, "messages": messages, "stream": True}
    # Attribute the request to the Galaxy user so proxies (e.g. LiteLLM) can
    # meter usage and apply per-user budgets/rate limits, via the standard
    # OpenAI `user` field.
    api_params["user"] = user_id()
    if temperature is not None:
        api_params["temperature"] = temperature

    answer_parts = []
    finish_reason = None
    with client.chat.completions.create(**api_params) as stream:
        for chunk in stream:
            if not chunk.choices:
                continue
            choice = chunk.choices[0]
            delta = choice.delta
            piece = getattr(delta, "content", None)
            if piece:
                answer_parts.append(piece)
            # Discard reasoning_content (chain-of-thought); keep only the answer.
            _ = getattr(delta, "reasoning_content", None)
            if choice.finish_reason is not None:
                finish_reason = choice.finish_reason
    return "".join(answer_parts), finish_reason


for attempt in range(max_retries):
    try:
        if model_type == "audio":
            answer, finish_reason = transcribe()
        elif model_type == "decision":
            answer, finish_reason = decide()
        else:
            answer, finish_reason = stream_completion()

        # An empty answer is never a usable dataset -- fail loudly before
        # writing instead of silently emitting a blank output.md.
        if not answer:
            if finish_reason == "length":
                sys.exit(
                    "The model exhausted its token budget before producing an "
                    "answer (finish_reason='length', empty content). The input "
                    "is likely too large for the model/proxy token limit; split "
                    "it into smaller chunks and re-run."
                )
            sys.exit(
                "The model returned an empty response with no answer content "
                f"(finish_reason={finish_reason!r}). The upstream model/proxy "
                "may have dropped the stream; try again or use a different model."
            )

        # Warn (but still write) when the result may be partial: a token-budget
        # cutoff, upstream content filtering, or a stream that ended without an
        # explicit stop signal.
        if finish_reason == "length":
            print(
                "WARNING: model output was truncated (finish_reason='length'). "
                "The written file is a PARTIAL result. For large inputs, split "
                "them into smaller chunks and re-run.",
                file=sys.stderr,
            )
        elif finish_reason == "content_filter":
            print(
                "WARNING: the model output was filtered by the upstream "
                "model/proxy (finish_reason='content_filter'). The written file "
                "may be partial or altered; please verify and re-run if needed.",
                file=sys.stderr,
            )
        elif finish_reason is None:
            print(
                "WARNING: the stream ended without an explicit stop signal "
                "(finish_reason is None). The written result may be incomplete; "
                "please verify and re-run if needed.",
                file=sys.stderr,
            )

        with open("output.md", "w") as f:
            f.write(answer)
        break
    except APITimeoutError as e:
        timeout_attempts += 1
        if attempt == max_retries - 1 or timeout_attempts > max_timeout_retries:
            sys.exit(
                f"Stopped after {timeout_attempts} timeout(s) "
                f"(cap {max_timeout_retries}). Last error: "
                f"{type(e).__name__}: {e}. The request may be too large for the "
                f"timeout budget ({request_timeout}s). Increase "
                f"LITELLM_REQUEST_TIMEOUT or reduce the input size."
            )
        sleep_time = min(2**attempt + random.uniform(0, 1), max_delay)
        print(
            f"{type(e).__name__} encountered ({e}). Timeout attempt "
            f"{timeout_attempts}/{max_timeout_retries}; retrying in "
            f"{sleep_time:.2f}s...",
            file=sys.stderr,
        )
        time.sleep(sleep_time)
    except retryable_errors as e:
        if getattr(e, "status_code", None) == 504:
            timeout_attempts += 1
            if timeout_attempts > max_timeout_retries:
                sys.exit(
                    f"The server timed out (504) after {timeout_attempts} attempt(s): {e}. "
                    "The request may be too large; reduce the input size."
                )
        if attempt == max_retries - 1:
            sys.exit(
                f"Max retries ({max_retries}) reached. Last error: "
                f"{type(e).__name__}: {e}"
            )
        sleep_time = min(2**attempt + random.uniform(0, 1), max_delay)
        if isinstance(e, RateLimitError) and hasattr(e, "response") and e.response is not None:
            retry_after = e.response.headers.get("retry-after")
            if retry_after:
                sleep_time = min(float(retry_after), max_delay)
        print(
            f"{type(e).__name__} encountered ({e}). Retrying in "
            f"{sleep_time:.2f} seconds...",
            file=sys.stderr,
        )
        time.sleep(sleep_time)
