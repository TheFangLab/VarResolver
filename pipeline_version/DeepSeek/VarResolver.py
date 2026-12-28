from openai import OpenAI
import sys
from typing import Optional, Generator, List, Dict, Any
import time
import json
import os
from datetime import datetime
import tiktoken
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
import queue
import subprocess
import re


# ----------------------------- Core classes (unchanged) --------------------------------
class DeepSeekReasoner:
    def __init__(self, api_key: str, base_url: str = "https://api.deepseek.com"):
        self.client = OpenAI(api_key=api_key, base_url=base_url)
        self.tokenizer = tiktoken.get_encoding("cl100k_base")
        self.is_openrouter = "openrouter" in (base_url or "").lower()

    def count_tokens(self, text: str) -> int:
        if not text:
            return 0
        return len(self.tokenizer.encode(text))

    def ask_with_reasoning(self,
                           prompt: str,
                           system_prompt: Optional[str] = None,
                           model: str = "deepseek-v4-flash",
                           temperature: float = 0.01,
                           max_tokens: int = 10000,
                           stream: bool = True,
                           silent: bool = True,
                           thinking: bool = True,
                           reasoning_effort: Optional[str] = None) -> dict:
        messages = []
        if system_prompt:
            messages.append({"role": "system", "content": system_prompt})
        messages.append({"role": "user", "content": prompt})
        input_tokens = self.count_tokens(prompt)
        if system_prompt:
            input_tokens += self.count_tokens(system_prompt)

        try:
            if stream:
                result = self._stream_reasoning(messages, model, temperature, max_tokens, input_tokens, silent, thinking, reasoning_effort)
                # Some providers ignore delta content when reasoning is enabled and
                # only fill message.content in a non-streaming response; retry once
                # without streaming before declaring the answer empty.
                if not result.get("answer"):
                    fallback = self._non_stream_reasoning(messages, model, temperature, max_tokens, input_tokens, thinking, reasoning_effort)
                    fallback["stream_fallback"] = True
                    fallback["stream_finish_reason"] = result.get("finish_reason")
                    return fallback
                return result
            else:
                return self._non_stream_reasoning(messages, model, temperature, max_tokens, input_tokens, thinking, reasoning_effort)
        except Exception as e:
            return {"error": str(e), "reasoning": "", "answer": "",
                    "input_tokens": input_tokens, "output_tokens": 0,
                    "reasoning_tokens": 0, "answer_tokens": 0}

    def _apply_thinking_options(self, request, model, thinking, reasoning_effort):
        """Map the CLI thinking switch onto each provider's own parameter."""
        if self.is_openrouter:
            reasoning = {"enabled": bool(thinking)}
            if thinking and reasoning_effort:
                reasoning["effort"] = reasoning_effort
            request["extra_body"] = {"reasoning": reasoning}
        elif "deepseek" in model.lower():
            extra = {}
            if thinking:
                extra["thinking"] = {"type": "enabled"}
                if reasoning_effort:
                    extra["reasoning_effort"] = reasoning_effort
            if extra:
                request["extra_body"] = extra

    @staticmethod
    def _extract_reasoning(source):
        """Collect reasoning text from all known provider shapes."""
        piece = getattr(source, "reasoning_content", None) or getattr(source, "reasoning", None)
        if piece:
            return piece
        details = getattr(source, "reasoning_details", None)
        if details:
            parts = []
            for item in details:
                if isinstance(item, dict):
                    parts.append(item.get("text") or item.get("content") or "")
            return "".join(parts)
        return ""

    def _stream_reasoning(self, messages, model, temperature, max_tokens, input_tokens, silent, thinking, reasoning_effort):
        request = {
            "model": model,
            "messages": messages,
            "temperature": temperature,
            "max_tokens": max_tokens,
            "stream": True,
        }
        if self.is_openrouter:
            request["stream_options"] = {"include_usage": True}
        self._apply_thinking_options(request, model, thinking, reasoning_effort)
        response = self.client.chat.completions.create(
            **request
        )
        reasoning_content = ""
        final_answer = ""
        finish_reason = None
        provider_usage = None
        if not silent:
            print("\n🤔 Reasoning process:", flush=True)
            print("-" * 40)
        for chunk in response:
            error_payload = getattr(chunk, "error", None)
            if error_payload:
                raise RuntimeError(f"provider stream error: {error_payload}")
            provider_usage = getattr(chunk, "usage", None) or provider_usage
            if not getattr(chunk, "choices", None):
                continue
            finish_reason = chunk.choices[0].finish_reason or finish_reason
            delta = chunk.choices[0].delta
            reasoning_piece = self._extract_reasoning(delta)
            if reasoning_piece:
                reasoning_content += reasoning_piece
                if not silent:
                    print(reasoning_piece, end="", flush=True)
            elif delta.content:
                final_answer += delta.content
        if not silent:
            print("\n" + "-" * 40)
            print("\n✨ Final answer:", flush=True)
            print(final_answer)
        reasoning_tokens = self.count_tokens(reasoning_content)
        answer_tokens = self.count_tokens(final_answer)
        output_tokens = reasoning_tokens + answer_tokens
        return {
            "reasoning": reasoning_content,
            "answer": final_answer,
            "full_response": reasoning_content + final_answer,
            "timestamp": datetime.now().isoformat(),
            "finish_reason": finish_reason,
            "provider_usage": provider_usage,
            "input_tokens": input_tokens,
            "output_tokens": output_tokens,
            "reasoning_tokens": reasoning_tokens,
            "answer_tokens": answer_tokens,
            "total_tokens": input_tokens + output_tokens
        }

    def _non_stream_reasoning(self, messages, model, temperature, max_tokens, input_tokens, thinking, reasoning_effort):
        request = {
            "model": model,
            "messages": messages,
            "temperature": temperature,
            "max_tokens": max_tokens,
            "stream": False,
        }
        self._apply_thinking_options(request, model, thinking, reasoning_effort)
        response = self.client.chat.completions.create(
            **request
        )
        final_answer = ""
        reasoning_content = self._extract_reasoning(response.choices[0].message)
        if response.choices[0].message.content:
            final_answer = response.choices[0].message.content
        reasoning_tokens = self.count_tokens(reasoning_content)
        answer_tokens = self.count_tokens(final_answer)
        output_tokens = reasoning_tokens + answer_tokens
        return {
            "reasoning": reasoning_content,
            "answer": final_answer,
            "full_response": reasoning_content + final_answer,
            "timestamp": datetime.now().isoformat(),
            "finish_reason": response.choices[0].finish_reason,
            "provider_usage": getattr(response, "usage", None),
            "input_tokens": input_tokens,
            "output_tokens": output_tokens,
            "reasoning_tokens": reasoning_tokens,
            "answer_tokens": answer_tokens,
            "total_tokens": input_tokens + output_tokens
        }

class ProgressDisplay:
    def __init__(self, total_tasks: int, refresh_interval: float = 0.1):
        self.total_tasks = total_tasks
        self.refresh_interval = refresh_interval
        self.completed_tasks = 0
        self.failed_tasks = 0
        self.running_tasks = 0
        self.start_time = time.time()
        self.lock = threading.Lock()
        self._stop = False

    def update(self, completed: int = 0, failed: int = 0, running: int = 0):
        with self.lock:
            self.completed_tasks += completed
            self.failed_tasks += failed
            self.running_tasks = running

    def display(self):
        try:
            while not self._stop:
                with self.lock:
                    completed = self.completed_tasks
                    failed = self.failed_tasks
                    running = self.running_tasks
                    total = self.total_tasks
                    elapsed = time.time() - self.start_time
                if total > 0:
                    percent = (completed + failed) / total * 100
                    speed = (completed + failed) / elapsed if elapsed > 0 else 0
                    remaining = (total - completed - failed) / speed if speed > 0 else 0
                    bar_length = 30
                    filled_length = int(bar_length * (completed + failed) / total)
                    bar = '█' * filled_length + '░' * (bar_length - filled_length)
                    sys.stdout.write(
                        f"\rProgress: [{bar}] {percent:.1f}% | ✅ Done: {completed}/{total} | ❌ Failed: {failed} | 🏃 Running: {running} | 📈 Speed: {speed:.1f}/s | ⏱️ Remaining: {remaining:.0f}s")
                    sys.stdout.flush()
                time.sleep(self.refresh_interval)
        except Exception:
            pass

    def stop(self):
        self._stop = True
        sys.stdout.write('\n')
        sys.stdout.flush()

    def finish(self):
        self._stop = True
        elapsed = time.time() - self.start_time
        with self.lock:
            completed = self.completed_tasks
            failed = self.failed_tasks
            total = self.total_tasks
        sys.stdout.write(
            f"\rProgress: [██████████████████████████████] 100.0% | ✅ Done: {completed}/{total} | ❌ Failed: {failed} | 🎉 Total time: {elapsed:.1f}s                                \n")
        sys.stdout.flush()


def find_abstract_span(text: str, variant: dict):
    """Return a zero-based, half-open mention span, or ``(None, None)``."""
    if not isinstance(text, str) or not isinstance(variant, dict):
        return None, None
    candidates = []
    for field in (
        "input_description", "Proteinvariant_HGVS_standardized_form",
        "cDNA_HGVS_standardized_form", "gDNA_standardized_form",
        "mDNA_HGVS_standardized_form",
    ):
        value = variant.get(field)
        if isinstance(value, str) and value.strip() and value.strip() not in candidates:
            candidates.append(value.strip())
    # LLM descriptions may include a shared list label (for example
    # ``promoter -286 G-->A``) that occurs only once before a comma-separated
    # list in the source abstract.  Also search its self-contained nucleotide
    # token so that the source mention can still be located precisely.
    for candidate in list(candidates):
        for fragment in re.findall(
            r"(?<![A-Za-z0-9])(?:[+-]?\d+\s*[ACGT]\s*(?:--?>|>|/)\s*[ACGT])",
            candidate,
            flags=re.IGNORECASE,
        ):
            if fragment not in candidates:
                candidates.append(fragment)
    candidates.sort(key=len, reverse=True)
    for candidate in candidates:
        pattern = re.sub(r"\\s+", r"\\s+", re.escape(candidate))
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if match:
            return match.start(), match.end()

    def compact(value):
        return [(char.lower(), pos) for pos, char in enumerate(value) if char.isalnum()]

    compact_text = compact(text)
    compact_text_string = "".join(char for char, _ in compact_text)
    for candidate in candidates:
        compact_candidate = "".join(char for char, _ in compact(candidate))
        if not compact_candidate:
            continue
        match = re.search(re.escape(compact_candidate), compact_text_string)
        if match:
            return compact_text[match.start()][1], compact_text[match.end() - 1][1] + 1
    return None, None

def parse_json_answer(answer: str):
    """Recover a JSON object from model output that may contain markdown fences
    or surrounding prose. Returns None when no valid JSON object is found."""
    text = (answer or "").strip()
    if not text:
        return None
    candidates = []
    if text.startswith("```") or "```" in text:
        cleaned = "\n".join(
            line for line in text.splitlines() if not line.strip().startswith("```")
        ).strip()
        candidates.append(cleaned)
    candidates.append(text)
    start, end = text.find("{"), text.rfind("}")
    if start != -1 and end > start:
        candidates.append(text[start:end + 1])
    for candidate in candidates:
        try:
            obj = json.loads(candidate)
        except Exception:
            continue
        if isinstance(obj, dict):
            return obj
    return None


def save_results_to_json(results, output_path):
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, 'w', encoding='utf-8') as f:
        json.dump(results, f, ensure_ascii=False, indent=2, default=str)
    return output_path

def calculate_cost(input_tokens: int, output_tokens: int, model: str = "deepseek-v4-flash") -> float:
    pricing = {
        "deepseek-reasoner": {"input": 0.14, "output": 0.28},
        "deepseek-chat": {"input": 0.14, "output": 0.28},
        "deepseek-v4-flash": {"input": 0.0, "output": 0.0},
    }
    # Pricing for third-party/preview aliases can differ by account; report
    # zero rather than silently applying an unrelated legacy price.
    model_key = model if model in pricing else "deepseek-v4-flash"
    input_cost = (input_tokens / 1_000_000) * pricing[model_key]["input"]
    output_cost = (output_tokens / 1_000_000) * pricing[model_key]["output"]
    return round(input_cost + output_cost, 6)

def process_single_item(item_info, reasoner, prompt_rule, model, progress_display, request_options=None):
    """
    Process a single item and return:
    - index (int)
    - variants (list of dicts, each containing variant fields + index)
    - token usage and cost fields (for statistics)
    - error (if any)
    """
    idx, text, item_order = item_info
    try:
        prompt = prompt_rule + text
        start_time = time.time()
        result = reasoner.ask_with_reasoning(
            prompt=prompt, model=model, stream=True, silent=True,
            **(request_options or {}),
        )
        elapsed = time.time() - start_time

        # Extract standardized_variants from answer
        answer = result.get("answer", "")
        variant_list = []
        parse_error = None
        if not answer:
            # Reasoning models can burn the whole max_tokens budget on reasoning,
            # leaving an empty answer; treat that as a failure so retries and
            # success statistics stay honest.
            usage = result.get("provider_usage")
            completion_tokens = getattr(usage, "completion_tokens", None) if usage else None
            fallback_note = ""
            if result.get("stream_fallback"):
                fallback_note = (
                    f", stream_fallback=True, stream_finish_reason={result.get('stream_finish_reason')}"
                )
            parse_error = (
                "empty answer (finish_reason="
                f"{result.get('finish_reason')}; reasoning_tokens={result.get('reasoning_tokens', 0)}, "
                f"answer_tokens={result.get('answer_tokens', 0)}, "
                f"provider_completion_tokens={completion_tokens}{fallback_note})"
            )
        else:
            try:
                answer_json = parse_json_answer(answer)
                if answer_json is None:
                    parse_error = f"answer is not valid JSON: {answer[:120]!r}"
                elif "standardized_variants" not in answer_json:
                    parse_error = (
                        "missing standardized_variants "
                        f"(top-level keys: {sorted(answer_json.keys())})"
                    )
                else:
                    variants = answer_json["standardized_variants"]
                    if isinstance(variants, list):
                        variant_list = []
                        # Flatten: each variant gets its own dict with index added
                        for v in variants:
                            flat_variant = v.copy()
                            flat_variant["index"] = idx
                            flat_variant["abstract_start"], flat_variant["abstract_end"] = find_abstract_span(text, flat_variant)
                            variant_list.append(flat_variant)
                    else:
                        parse_error = "standardized_variants is not an array"
            except Exception as exc:
                parse_error = f"answer is not valid JSON: {exc}"

        cost = calculate_cost(result.get("input_tokens", 0), result.get("output_tokens", 0), model)

        # Return structure for statistics (still needed for progress)
        current_result = {
            "index": idx,
            "_batch_order": item_order,
            "variants": variant_list,      # flattened list of variant objects
            "error": parse_error,
            "processing_time_seconds": round(elapsed, 6),
            "timestamp": datetime.now().isoformat(),
            "input_tokens": result.get("input_tokens", 0),
            "output_tokens": result.get("output_tokens", 0),
            "reasoning_tokens": result.get("reasoning_tokens", 0),
            "answer_tokens": result.get("answer_tokens", 0),
            "total_tokens": result.get("total_tokens", 0),
            "estimated_cost_usd": round(cost, 6)
        }
        if parse_error:
            progress_display.update(failed=1)
        else:
            progress_display.update(completed=1)
        return current_result

    except Exception as e:
        error_result = {
            "index": idx,
            "_batch_order": item_order,
            "variants": [],
            "error": str(e),
            "timestamp": datetime.now().isoformat(),
            "input_tokens": 0, "output_tokens": 0, "reasoning_tokens": 0,
            "answer_tokens": 0, "total_tokens": 0, "estimated_cost_usd": 0
        }
        progress_display.update(failed=1)
        return error_result


def batch_process(json_file_path: str, reasoner: DeepSeekReasoner, prompt_rule: str,
                  model: str, max_workers: int = 24, save_interval: int = 1000,
                  request_interval: float = 3.0,
                  request_options: Optional[dict] = None):
    """
    Batch process a JSON file (format: [{"index": ..., "text": ...}]).
    Saves checkpoints (full details) and a final flattened JSON array where each object
    contains 'index' plus all fields from standardized_variants.

    ``request_interval`` is the delay (seconds, 0 = fire at once) between launching
    concurrent requests: workers stay parallel, but starts are spread out so the API
    does not receive a burst.
    """
    try:
        with open(json_file_path, 'r', encoding='utf-8') as f:
            data = json.load(f)
        if not isinstance(data, list):
            print("❌ JSON file format error: expected top-level array")
            return
        items = []
        for item in data:
            if "index" in item and "text" in item:
                items.append((item["index"], item["text"], len(items)))
            else:
                print(f"⚠️ Skipping invalid item: missing 'index' or 'text' field -> {item}")
        if not items:
            print("❌ No valid items to process")
            return
    except Exception as e:
        print(f"❌ Failed to read JSON file: {e}")
        return

    total_tasks = len(items)
    interval = max(0.0, float(request_interval or 0))
    print(f"🎯 Starting batch processing of {total_tasks} items...")
    print(f"⚙️  Using {max_workers} threads for parallel processing")
    print(f"🤖 Using model: {model}")
    print(f"⏱️  Request launch interval: {interval}s (0 = fire at once)")
    print()

    progress = ProgressDisplay(total_tasks=total_tasks)
    progress_thread = threading.Thread(target=progress.display, daemon=True)
    progress_thread.start()

    all_results = []          # stores per-item result (with variant list)
    all_flattened_variants = []  # final flat array of variant objects
    total_input_tokens = total_output_tokens = total_reasoning_tokens = total_answer_tokens = 0
    total_cost = 0.0
    last_save_count = 0
    checkpoint_counter = 1
    os.makedirs("./output", exist_ok=True)

    # Count only tasks that are actually inside process_single_item, not every
    # submitted-but-unfinished future (otherwise workers=2 shows "Running: 22").
    running_state = {"count": 0}
    running_lock = threading.Lock()

    def tracked_process(item):
        with running_lock:
            running_state["count"] += 1
        try:
            return process_single_item(item, reasoner, prompt_rule, model, progress, request_options)
        finally:
            with running_lock:
                running_state["count"] -= 1

    def update_running_tasks():
        while True:
            with running_lock:
                running = running_state["count"]
            progress.update(running=running)
            time.sleep(0.5)

    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        # Submit one request every ``interval`` seconds: tasks still run in
        # parallel, but the API sees a rolling stream instead of a burst.
        future_to_item = {}
        running_thread = threading.Thread(target=update_running_tasks, daemon=True)
        running_thread.start()
        for position, item in enumerate(items):
            if position and interval > 0:
                time.sleep(interval)
            future_to_item[executor.submit(tracked_process, item)] = item

        for future in as_completed(future_to_item):
            try:
                result = future.result()
                all_results.append(result)
                if result.get("error"):
                    print(f"❌ Item {result.get('index')} failed: {result['error']}")

                # Accumulate statistics
                if not result.get("error"):
                    total_input_tokens += result.get("input_tokens", 0)
                    total_output_tokens += result.get("output_tokens", 0)
                    total_reasoning_tokens += result.get("reasoning_tokens", 0)
                    total_answer_tokens += result.get("answer_tokens", 0)
                    total_cost += result.get("estimated_cost_usd", 0)
                    # Flatten after all futures complete so input/JSON order,
                    # rather than completion timing, controls var_index.

                # Incremental save (full per‑item details, useful for debugging)
                if len(all_results) - last_save_count >= save_interval:
                    checkpoint_path = f"./output/batch_checkpoint_{datetime.now().strftime('%Y%m%d_%H%M%S')}_{checkpoint_counter}.json"
                    save_results_to_json(all_results, checkpoint_path)
                    print(f"\n💾 [Incremental save] Processed {len(all_results)} items, saved checkpoint: {checkpoint_path}")
                    last_save_count = len(all_results)
                    checkpoint_counter += 1
            except Exception as e:
                item = future_to_item[future]
                error_result = {
                    "index": item[0],
                    "_batch_order": item[2],
                    "variants": [],
                    "error": str(e),
                    "timestamp": datetime.now().isoformat(),
                    "input_tokens": 0, "output_tokens": 0, "reasoning_tokens": 0,
                    "answer_tokens": 0, "total_tokens": 0, "estimated_cost_usd": 0
                }
                all_results.append(error_result)
                progress.update(failed=1)

    progress.finish()

    all_results.sort(key=lambda result: result.get("_batch_order", 0))
    all_flattened_variants = [
        variant
        for result in all_results
        if not result.get("error")
        for variant in result.get("variants", [])
    ]

    # Assign a unique identity to every flattened LLM variant.  ``index`` is
    # the source-text/item index and is intentionally not unique when one
    # abstract contains multiple variants; ``var_index`` is the stable key
    # shared by A.json, B.csv and the merged C.json.
    for var_index, variant in enumerate(all_flattened_variants, start=1):
        variant["var_index"] = var_index

    # Save final flattened JSON array (A.json)
    time_stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    final_path = f"./output/batch_results_{time_stamp}.json"
    save_results_to_json(all_flattened_variants, final_path)

    # Statistics
    success_count = len([r for r in all_results if not r.get("error")])
    failed_count = len([r for r in all_results if r.get("error")])
    total_variants = len(all_flattened_variants)

    print("\n" + "=" * 80)
    print("🎉 Batch processing completed! Summary statistics:")
    print("=" * 80)
    print(f"📊 Processing stats:")
    print(f"  - Total items: {total_tasks}")
    print(f"  - Successful: {success_count}")
    print(f"  - Failed: {failed_count}")
    print(f"  - Total extracted variants: {total_variants}")
    print(f"  - Success rate: {success_count/total_tasks*100:.1f}%")
    print(f"\n📈 Token statistics:")
    print(f"  - Total input tokens: {total_input_tokens:,}")
    print(f"  - Total answer tokens: {total_answer_tokens:,}")
    print(f"  - Total output tokens: {total_output_tokens:,}")
    print(f"  - Total tokens: {total_input_tokens+total_output_tokens:,}")
    print(f"\n💾 Flattened results (one object per variant) saved to: {final_path}")
    print("=" * 80)

    script_dir = os.path.dirname(os.path.abspath(__file__))
    tool_dir = os.path.abspath(os.path.join(script_dir, '..', 'src'))
    model_name = os.path.basename(script_dir)

    # Build command: python run_VarResolver_tool.py --file_path "../<json_filename>" --csv_name <csv_filename>
    csv_filename = f"./output/batch_results_{time_stamp}.csv"
    cmd = [
        'python', 'batch_run_VarResolver_tool.py',
        '--input_file', os.path.join('..', model_name, final_path),
        '--output_file', os.path.join('..', model_name, csv_filename),
        '--max_workers', str(max_workers)
    ]

    print(f"\n🚀 Running VarResolver standardization tool...")
    print(f"Command: {' '.join(cmd)}")
    print(f"Working directory: {tool_dir}")

    process = subprocess.Popen(
        cmd,
        cwd=tool_dir,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
        encoding='utf-8',
        errors='ignore'
    )

    # Wait and capture output
    stdout, _ = process.communicate()
    if process.returncode == 0:
        print(f"✅ Standardization completed, CSV saved to {csv_filename}")
    else:
        print(f"❌ Standardization failed with code {process.returncode}")
        print(stdout)

# ----------------------------- Single processing function --------------------------------
def single_process(reasoner: DeepSeekReasoner, prompt_rule: str, model: str):
    """Real-time single processing with JSON validation and optional VarResolver standardization"""
    print("\n📝 Entering single processing mode (type 'exit' or 'quit' to return to menu)")
    while True:
        print("\n" + "-" * 40)
        user_input = input("Please paste the text to process (or type exit/quit): ").strip()
        if user_input.lower() in ('exit', 'quit'):
            break
        if not user_input:
            print("❌ Text cannot be empty, please try again")
            continue

        print("🔄 Processing...\n")
        try:
            prompt = prompt_rule + user_input
            result = reasoner.ask_with_reasoning(
                prompt=prompt,
                model=model,
                stream=True,
                silent=False
            )
            if result.get("error"):
                print(f"\n❌ Processing error: {result['error']}")
            else:
                print("\n" + "-" * 40)
                print("📊 Statistics:")
                print(f"  - Input tokens: {result.get('input_tokens', 0)}")
                print(f"  - Output tokens: {result.get('output_tokens', 0)}")
                cost = calculate_cost(result.get('input_tokens', 0), result.get('output_tokens', 0), model)
                print(f"  - Estimated cost: ${cost}")

                # Extract answer and try to parse JSON
                answer = result.get("answer", "")
                if not answer:
                    print("⚠️ No answer content to process.")
                    continue

                try:
                    answer_json = json.loads(answer)
                    variants = answer_json.get("standardized_variants", [])
                    if not variants:
                        print("⚠️ No 'standardized_variants' field found or it is empty.")
                        # Optionally show raw answer for debugging
                        print("Raw answer (first 500 chars):", answer[:500])
                        continue

                    # Show the extracted variants (pretty print)
                    print("\n🔍 Extracted standardized_variants:")
                    print(json.dumps(variants, ensure_ascii=False, indent=2))

                    # Ask user to confirm
                    confirm = input("\n✅ Please check the JSON output above. Save and proceed with standardization? (y/n): ").strip().lower()
                    if confirm != 'y':
                        print("Save cancelled.")
                        continue

                    # Save JSON file (only the variants array)
                    timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
                    json_filename = f"./output/standardized_variants_{timestamp}.json"
                    csv_filename = f"./output/standardized_variants_{timestamp}.csv"

                    os.makedirs(os.path.dirname(json_filename), exist_ok=True)
                    with open(json_filename, 'w', encoding='utf-8') as f:
                        json.dump(variants, f, ensure_ascii=False, indent=2)
                    print(f"✅ Saved {len(variants)} variant(s) to: {json_filename}")

                    # --- Call VarResolver tool ---
                    script_dir = os.path.dirname(os.path.abspath(__file__))
                    tool_dir = os.path.abspath(os.path.join(script_dir, '..', 'src'))
                    model_name = os.path.basename(script_dir)

                    # Build command: python run_VarResolver_tool.py --file_path "../<json_filename>" --csv_name <csv_filename>
                    cmd = [
                        'python', 'run_VarResolver_tool.py',
                        '--file_path', os.path.join('..', model_name, json_filename),
                        '--csv_name', os.path.join('..', model_name, csv_filename)
                    ]

                    print(f"\n🚀 Running VarResolver standardization tool...")
                    print(f"Command: {' '.join(cmd)}")
                    print(f"Working directory: {tool_dir}")

                    process = subprocess.Popen(
                        cmd,
                        cwd=tool_dir,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.STDOUT,
                        text=True,
                        bufsize=1,
                        encoding='utf-8',
                        errors='ignore'
                    )

                    # Wait and capture output
                    stdout, _ = process.communicate()
                    if process.returncode == 0:
                        print(f"✅ Standardization completed, CSV saved to {csv_filename}")
                    else:
                        print(f"❌ Standardization failed with code {process.returncode}")
                        print(stdout)

                    print("\nfinished")

                except json.JSONDecodeError as e:
                    print(f"❌ Failed to parse answer as JSON: {e}")
                    print("Raw answer (first 500 chars):", answer[:500])
        except Exception as e:
            print(f"\n❌ Exception occurred: {e}")
# ----------------------------- Main function with mode selection --------------------------------
def get_api_key():
    """Get API key: first from environment variable, else manual input"""
    key = os.getenv("DEEPSEEK_API_KEY")
    if key:
        return key
    print("Environment variable DEEPSEEK_API_KEY not set")
    key = input("Please enter your DeepSeek API key: ").strip()
    if not key:
        print("❌ API key cannot be empty. Exiting.")
        sys.exit(1)
    return key

def main():
    max_workers = 2

    # Check dependencies
    try:
        import tiktoken
    except ImportError:
        print("❌ Missing dependency: tiktoken")
        print("Run: pip install tiktoken")
        sys.exit(1)

    print("=" * 60)
    print("🚀 DeepSeek Reasoning Tool")
    print("=" * 60)

    # Get API key
    api_key = get_api_key()
    base_url = "https://api.deepseek.com"
    model = "deepseek-v4-flash"
    save_interval = 1000

    # Prompt rule (modify as needed)
    prompt_rule = """You are an expert model for extracting and standardizing natural language descriptions of genetic variants. You will follow my requirements step by step and ultimately complete formal standardization of the variants, such as HGVS format (c., p., g., m.) or VarLingua format: Genesymbol|region|index|relative_index|variant.

- `region` options: codon, intron, exon, 5_prime, 3_prime, UNK
- `index`: If region is codon/intron/exon, fill specific number (multi-digit connected by underscores, e.g., 300_301); if 5_prime or 3_prime, fill "UNK" (or UNK per context)
- `relative_index`: Position relative to that region (e.g., 5th site in exon5 write as 5; upstream 4bp write as -4; 2nd base of codon write as 2; final site of exon4 write as -1; 20-22th deletion write as 20_22; first site of exon4 is +1; if unknown write UNK)
- 'variant':
  - Single nucleotide: snv_A>G
  - Complete codon substitution: snv_CGA>TGA (if available, rather than snv_T>G)
  - Unknown: snv_UNK
  - deletion: del_ATG / del_UNK
  - insertion: ins_AT / ins_UNK
  - delins: delins_GG>AA
  - tandem repeat(Prioritize using HGVS for this type as RULE: Tandem Repeats; just convert to VarLingua only when absolutely necessary.): TR_CAG3>4 (Applies when the number of repeats of a sequence unit is ≥ 2 and changes; 'CAG' is the repeated unit, '3>4' indicates the repeat count changes from 3 to 4.) --> Usually, apply tandem repeats when the original text contains keywords like "repeat".
  - Use UNK for undeterminable sequences.

pos_law:
If a variant description contains coordinate numbers:
- If explicitly stated as c., it is a cDNA coordinate. -->> Once completed, immediately terminate the analysis of the location.
- If not explicitly stated as c., follow these rules to determine:
  - p.1. If the variant description includes a codon position and an ambiguous g. number or just a number (e.g., variant in codon 51, 4571, C>T), determine if 4571 could be a cDNA coordinate. Since codon 51 spans bases 151-153 (51*3-2 to 51*3), 4571 is not within this range, thus 4571 is not considered a cDNA coordinate, and you should use codon to describe the variant and end up analyzing the loc. If it were variant in codon 51, 152, C>T, 152 falls within 151-153, so 152 is considered a cDNA coordinate, yielding c.152C>T. -->> Once completed, immediately terminate the analysis of the location.
  - p.2. If there is no codon description, refer to other variant descriptions in the context to determine coordinate type:
    - p.2.1 If other variants have codon descriptions (not this one), use method p.1 to see if those variants use cDNA coordinates. If they do, this variant likely also uses cDNA coordinates; if not, this variant likely does not. Example: variant in codon 51, 152, C>T, another 189 C>T -> the latter is c.189C>T; variant in codon 51, 1522, C>T, another 1799 C>T -> the latter is g.1799C>T. -->> Once completed, immediately terminate the analysis of the location.
    - p.2.3 If neither this variant nor others have codon descriptions, and there is NO mention of exon, intron, 5_prime, or 3_prime, then numbers ≤1000 are typically cDNA coordinates (e.g., variant in 472, C--T ->> c.472C>T; variant in 472+11, C--T ->> c.472+11C>T; variant in 315-5, A--G ->> c,315-5A>G). Numbers >10000 are typically g. coordinates (e.g., variant in 12530, C--T ->> g.12530C>T). Numbers between 1000-10000 should output c. HGVS forms (e.g., variant in 4721, C>T ->> c.4721C>T, C to T in 3354+5 ->> c.3354+5C>T). -->> Once completed, immediately terminate the analysis of the location.
    - p.2.4 If neither this variant nor others have codon descriptions, but a gene region (exon, intron, 5_prime, 3_prime) is specified, analyze specifically. If upstream/downstream positions relative to the region are mentioned, follow VarLingua `relative_index` rules (e.g., APOE|exon|7|+5|snv_C>T for "exon 7, +5 C>T"). Otherwise, refer to p.2.3 for c./g. determination. -->> Once completed, immediately terminate the analysis of the location.
  - P.S.
    1. Common patterns: IVS-1-5C>T, APOE -> APOE|intron|1|5|snv_C>T; IVS-1+5C>T, APOE -> APOE|intron|1|5|snv_C>T; IVS-1+5-9delTACCG, APOE -> APOE|intron|1|5_9|del_TACCG; EX-1+5C>T, APOE -> APOE|exon|1|5|snv_C>T; EX-1-5C>T, APOE -> APOE|exon|1|5|snv_C>T.
    2. nt1 is equivalent to +1. APOE|intron|1|5|snv_C>T = APOE IVS-1-5C>T = APOE IVS-1 nt5C>T = APOE IVS-1-nt5C>T
    3. Some articles irregularly use g., c. Note: if g.Z C>T appears with Z<1000, change to c.Z C>T.
    4. For notations like A205T: If the context clearly indicates it's a nucleotide change (e.g., "nucleotide 205 A>T"), use c.205A>T. If the letter corresponds to a standard amino acid abbreviation (A=Ala, C=Cys, D=Asp, etc.) and the context is ambiguous, check surrounding text. If other variants use codon numbers or protein notation, interpret as amino acid change (e.g., p.Ala205Thr). If other variants use cDNA coordinates, interpret as c.205A>T.
    5. Donor sites and splicing sites typically refer to the boundaries of introns and exons. Donor sites are usually at the 5' end of introns (positive positions from the intron start). Acceptor sites are usually at the 3' end of introns (negative positions relative to the exon). Interpret accordingly.
    6. Note that if it is confirmed to be a variation within the intron region and without any cDNA pos information, the format VarLingua must be used.
    
<<Variant-Codon Table>>:
TTT -> Phe, TTC -> Phe, TTA -> Leu, TTG -> Leu,
TCT -> Ser, TCC -> Ser, TCA -> Ser, TCG -> Ser,
TAT -> Tyr, TAC -> Tyr, TAA -> Ter (STOP), TAG -> Ter,
TGT -> Cys, TGC -> Cys, TGA -> Ter (STOP), TGG -> Trp,
CTT -> Leu, CTC -> Leu, CTA -> Leu, CTG -> Leu,
CCT -> Pro, CCC -> Pro, CCA -> Pro, CCG -> Pro,
CAT -> His, CAC -> His, CAA -> Gln, CAG -> Gln,
CGT -> Arg, CGC -> Arg, CGA -> Arg, CGG -> Arg,
ATT -> Ile, ATC -> Ile, ATA -> Ile, ATG -> Met,
ACT -> Thr, ACC -> Thr, ACA -> Thr, ACG -> Thr,
AAT -> Asn, AAC -> Asn, AAA -> Lys, AAG -> Lys,
AGT -> Ser, AGC -> Ser, AGA -> Arg, AGG -> Arg,
GTT -> Val, GTC -> Val, GTA -> Val, GTG -> Val,
GCT -> Ala, GCC -> Ala, GCA -> Ala, GCG -> Ala,
GAT -> Asp, DAC -> Asp, GAA -> Glu, GAG -> Glu,
GGT -> Gly, GGC -> Gly, GGA -> Gly, GGG -> Gly

Start -> Step-by-step prompt:
1) Carefully count the number of variants. Result in JSON format: {"genes": [{"symbol": "GENE", "variant_count": 1}, ...]}(The process of calculating variation does not require a detailed and in-depth analysis of the variation.)
2) Extract descriptions for each variant. Result in JSON format: {"evidences": {"GENE": ["sentence1", "sentence2"]}}(The narration of variation only requires distinguishing between different variations and cutting the corresponding expressions. There is no need for a detailed and in-depth analysis of the types of variation.)
3) Classify each variant description (IVS/ES variant should be transferred to VarLingua not HGVS):

Step 1: If variant description involves codon, proceed. If no codon description, skip to Step 2.

(a.x) SNV-type codon (refers only to variants that change a single base; if it is a whole-codon substitution involving 2 or 3 base changes, refer to a***, just can use VarLingua style). If not, skip to (b.x).
  (a.1) Sufficient information and directly states amino acid change: 153, A->G, codon 51 Arg to Ter or mutation codon 51 (Arg -- Ter), mutation codon 51 (Arg > Ter). Can be directly converted to HGVS form in protein: p.Arg51Ter, once completed, immediately terminate the analysis of this variation.
    Note 1: If only states ATG--ACG codon 51, consult <<Variant-Codon Table>> to convert codons to amino acids first, then to HGVS--> (once completed, immediately terminate the analysis of this variation). If not a complete change from original to variant (clear amino acid1 -> clear amino acid2, or ATC->ATG), see (a.2).
    Note 2: For amino acid changes that can be expressed in HGVS format, always use the three-letter amino acid code. For synonymous mutations, do not use the "=" sign; instead write the same amino acid (e.g., p.Thr45Thr instead of p.Thr45=).
  (a.2) If ambiguous amino acid1 -> clear amino acid2, or clear amino acid1 -> ambiguous amino acid2, or ATC>unknown codon, or unknown codon>ATC, use VarLingua form. Examples: APOE|codon|51|UNK|snv_UNK>Arg (ambiguous aa1->clear aa2), APOE|codon|51|UNK|snv_Arg>UNK (clear aa1->ambiguous aa2), APOE|codon|51|UNK|snv_ATC>UNK (ATC>unknown codon), APOE|codon|51|UNK|snv_UNK>ATC (unknown codon>ATC)--->once completed, immediately terminate the analysis of this variation. If still not applicable, refer to a.4.
  (a.3) SNV description like APOE codon 51 A-->T: directly use VarLingua form: APOE|codon|51|UNK|snv_A>T--> Once completed, immediately terminate the analysis of this variation
  (a.4) If completely unknown: APOE|codon|51|UNK|snv_UNK. -->> Once completed, immediately terminate the analysis of this variation

a***: APOE codon 51 ATG to TGC → APOE|codon|51|UNK|delins_ATG>TGC   


(b.x) Non-SNV, non-frameshift variants (if not, skip to (c.x)), including complete amino acid deletion, duplication, insertion/deletion, or insertion, e.g., codon 51 deletion, codon 51 duplication, codon 51 deletion and Arg insertion.
  (b.1) Check if the variant can be written in valid protein (p.) HGVS form (including but not limited to E500del, E400dup, Cys28delinsTrpVal, etc.) OR if a corresponding cDNA (c.) HGVS description exists (e.g., 148_150del). If yes, directly return the respective HGVS p. or c. form (refer to pos_law)-->Once completed, immediately terminate the analysis of this variation. If neither is found, adhere to principle: a variant with codon must not use g. -> execute (b.2).
  (b.2) Use VarLingua form: Genesymbol|region|index|relative_index|variant. 
        Examples: 
        1. codon 51 deletion in APOE -> APOE|codon|51|UNK|del_all; 
        2. codon 2-3 deletion in APOE -> APOE|codon|2_3|UNK|del_all; 
        3. codon 51 duplication in APOE -> APOE|codon|51|UNK|dup_all; 
        4. codon 51 deletion and Arg insertion -> APOE|codon|51|UNK|delins_Arg; 
        5. Arg insertion between codon 51 and codon 52 -> APOE|codon|51_52|UNK|ins_Arg. 
        once completed, immediately terminate the analysis of this variation.


(c.x) Non-SNV: frameshift variants.
  (c.1) Check if description other than codon exists, e.g., cDNA description like 141_142del. If yes, directly return c. form, e.g., c.141_142del (keep coordinates and number of bases consistent)-->Once completed, immediately terminate the analysis of this variation. If not, execute (c.2).
  (c.2) If there is description about codon variant, use VarLingua. Examples:
        Map natural language variant descriptions to structured format as shown below.  
        - For del/dup/ins: if original bases are known, use "original>new"; otherwise just list the changed/inserted bases.  
        - For delins: always use "original>new"; if original is unknown, use "UNK>new".
        
        VarLingua: codon 51 del A → APOE|codon|51|UNK|del_A  
        VarLingua: codon 51 del AT → APOE|codon|51|UNK|del_AT  
        VarLingua: codon 51 ATC to TC → APOE|codon|51|UNK|del_ATC>TC  
        VarLingua: codon 51 GGT to T → APOE|codon|51|UNK|del_GGT>T  
        VarLingua: codon 51 AT to TGC → APOE|codon|51|UNK|delins_AT>TGC  
        VarLingua: codon 51 dup AT → APOE|codon|51|UNK|dup_AT  
        VarLingua: ins AT in codon 51/52 → APOE|codon|51_52|UNK|ins_AT
  Once completed, immediately terminate the analysis of this variation. If neither (c.1) nor (c.2) can resolve, see (c.3).
  (c.3) If (c.1),(c.2) cannot resolve but text has descriptions like p.Ser17fs, p.Ser17dup, p.Glu17del, then use those-->Once completed, immediately terminate the analysis of this variation. If still not resolved, see (c.4).
  (c.4) If none exist, directly output VarLingua: APOE|codon|UNK|UNK|snv_UNK (write known information)-->Once completed, immediately terminate the analysis of this variation.

Step 2: If variant has no codon description.
d. No codon-type description.
  (d.1) Refer to pos_law to determine coordinates, then execute d.2 (if variant description specifies m., directly return answer, skip d.2,d.3).
  (d.2) If returned coordinates are c. or g. (if not c./g., skip to d.3), output HGVS form directly, e.g., c.147C>T, c.159_162del, g.4599_4799del (keep coordinates and number of bases consistent). For insertions, always use the format that specifies both flanking bases (e.g., c.477_478insT, not c.477insT)-->Once completed, immediately terminate the analysis of this variation.
  (d.3) If 5_prime or 3_prime, if relative_index is specified, can write directly as HGVS, e.g., variant C>T, -15, 5_prime -> c.-15C>T; variant C>T, 15, 3_prime -> c.*15C>T; If returned coordinates involve gene regions (exon, intron, 5_prime, 3_prime): if exon/intron, write in VarLingua form.-->Once completed, immediately terminate the analysis of this variation.

Step 3: If Steps 1 and 2 cannot resolve long sequence variants:
For unresolved long variants:
- If ISCN: Route to [ISCN SV Extraction Module].
- If Non-ISCN: Standardize to VarLingua format `Genesymbol|region|index|relative_index|variant`.
- Else: Abort extraction.

Finally, check if HGVS or VarLingua format has errors, conforms to standards.
Final output JSON format:

{
  "genes": [
    {
      "symbol": "gene_symbol",
      "variant_count": variant_count
    }
  ],
  "evidences": {
    "gene_symbol": [
      "evidence_text1",
      "evidence_text2"
    ]
  },
  "standardized_variants": [
    // Type 1: VarLingua format
    {
      "genesymbol": "genesymbol",(All letters are capitalized)
      "transcription_id": "transcription_id",
      "input_description": "original_variant_description",
      "VarLingua_standardized_form": "standardized_form",
      "type": "VarLingua"
    },
    // Type 2: HGVS format
    {
      "genesymbol": "genesymbol",(All letters are capitalized)
      "transcription_id": "transcription_id",
      "input_description": "original_variant_description",
      "chromosome": "chromosome_number",
      "cDNA_HGVS_standardized_form": "cDNA_form",
      "Proteinvariant_HGVS_standardized_form": "pProtein_form",## Warning: For SNVs only, if both forms exist and (p_coordinate * 3 - 2) <= cdna_coordinate <= (p_coordinate * 3) is not met, keep only Proteinvariant_HGVS_standardized_form; for non-SNVs, bypass this check and directly populate cDNA_HGVS_standardized_form.
      "mDNA_HGVS_standardized_form": "mDNA_form",
      "gDNA_standardized_form": "gDNA_form",
      "type": "HGVS"
    }
  ]
}

Note: 
- "standardized_variants" is an array containing objects of EITHER Type 1 OR Type 2 (not both)
- The "type" field determines which fields are present in each object
- Any field that does not have a corresponding value must be output as an empty string
- GeneSymbol should be presented in the official and conventional symbol format.


### RULE: Tandem Repeats
1. **Priority:** HGVS `c.` nomenclature (Default) > VarLingua (Only if HGVS is impossible).
2. **Validation:** The output MUST strictly match the following Regular Expression: 
   `^c\.[-\*]?\d+(?:[+-]\d+)?(?:_[-\*]?\d+(?:[+-]\d+)?)?[ACGTN]+\[\d+\]$`
   **CRITICAL 1:** Decisively reject any similar but non-compliant formats (e.g., uncertain repeat ranges like `(6_8)`), and mustn't think any more. Do NOT attempt to convert these invalid formats to VarLingua; simply discard them.
   **CRITICAL 2:** When extracting variant descriptions, treat specific allele observations (e.g., c.1210-12T[7]) found in results or haplotypes as valid, distinct variants if they perfectly match the Tandem Repeat Regex, EVEN IF their parent polymorphic locus (e.g., with a range like (5_9)) was discarded due to non-compliance.

### ISCN Structural Variant (SV) Extraction Module ###
1. Pattern Match: Strictly extract ISCN variants using regex `/(?:t\(\d+;\d+\)\([pq]\d+(?:\.\d+)?;[pq]\d+(?:\.\d+)?\)|inv\(\d+\)\([pq]\d+(?:\.\d+)?[pq]\d+(?:\.\d+)?\)|(?:del|dup)\(\d+\)\([pq]\d+(?:\.\d+)?\))/i`. Exclude all other irrelevant formats.
2. Type Classification: Map the matched prefix to its specific SV type:
   - 't' -> Translocation
   - 'inv' -> Inversion
   - 'del' -> Microdeletion
   - 'dup' -> Duplication
3. Output Assignment: Directly output the extracted `ISCN_String` into the `cDNA_HGVS_standardized_form` field. (Directive: Treat this field as a universal output container for pipeline schema compatibility. Do NOT attempt to convert the ISCN string into genomic coordinates).
4. Global Nomenclature Priority: If standard molecular notations co-occur in context, strictly maintain the `p. > c. > g.` functional hierarchy priority.


Now, please process the following input (you have many steps, execute quickly, efficiently, and accurately without delay)."""


    # Initialize reasoner
    try:
        reasoner = DeepSeekReasoner(api_key=api_key, base_url=base_url)
        print("✅ DeepSeek client initialized successfully\n")
    except Exception as e:
        print(f"❌ Initialization failed: {e}")
        return

    # Mode selection loop
    while True:
        print("\nPlease select processing mode:")
        print(
            "1. Batch processing (read from JSON file, format: [{\"index\":..., \"text\":...}]) e.g., ./text_json.json")
        print(
            "2. Real-time single processing (paste text directly) e.g., \"In the patient, APOE a novel variant C > A at codon 130 was identified, together with a c.461G>T change.\"")
        print("3. Exit")
        choice = input("Enter number (1/2/3): ").strip()

        if choice == '1':
            json_path = input("Enter path to JSON file: ").strip()
            if not os.path.exists(json_path):
                print("❌ File does not exist. Please check the path.")
                continue
            batch_process(json_path, reasoner, prompt_rule, model, max_workers, save_interval)
        elif choice == '2':
            single_process(reasoner, prompt_rule, model)
        elif choice == '3':
            print("👋 Goodbye!")
            break
        else:
            print("❌ Invalid input. Please enter 1, 2, or 3.")

if __name__ == "__main__":
    main()
