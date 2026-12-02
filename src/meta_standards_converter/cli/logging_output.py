# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""CLI-owned log sinks and bounded, stderr-only progress rendering."""
from collections import Counter
from contextvars import ContextVar
from datetime import datetime, timezone
from functools import wraps
import json
import logging
import shutil
import sys
import threading
import time

from meta_standards_converter.operational_events import redact
from meta_standards_converter.conversion_logging import current, _labels, _span

_session = ContextVar("msc_cli_logging", default=None)
_cli_lock = threading.RLock()


def event_for(record):
    if hasattr(record, "msc_event"):
        return record.msc_event
    run = current()
    span = _span.get()
    return dict(schema_version="1.0", timestamp=datetime.fromtimestamp(record.created, timezone.utc).isoformat(),
        repository="meta_standards_converter", component=record.name, event_type="log",
        level=record.levelname, run_id=run.id if run else None, stage=span.name if span else None,
        status=None, duration_seconds=None,
        attributes=redact(dict(_labels.get()) | {"message": record.getMessage()}))


class EventFormatter(logging.Formatter):
    def __init__(self, *, jsonl=False, timestamps=False):
        super().__init__()
        self.jsonl = jsonl
        self.timestamps = timestamps

    def format(self, record):
        event = event_for(record)
        if self.jsonl:
            return json.dumps(event, ensure_ascii=True, separators=(",", ":"))
        attributes = event["attributes"]
        prefix = (event["timestamp"] + " ") if self.timestamps else ""
        prefix += event["level"] + " " + event["component"] + ": "
        if event["event_type"] == "log":
            return prefix + attributes["message"]
        bits = [event["event_type"]]
        for key in ("run_id", "stage", "status"):
            if event.get(key) is not None:
                bits.append(f"{key}={event[key]}")
        for key, value in attributes.items():
            bits.append(f"{key}={json.dumps(value, ensure_ascii=True) if isinstance(value, (dict, list)) else value}")
        if event["duration_seconds"] is not None:
            bits.append(f"elapsed_s={event['duration_seconds']:.3f}")
        return prefix + " ".join(bits)


class ProgressRenderer:
    def __init__(self, stream, *, mode="auto", quiet=False, clock=time.monotonic,
                 width=None, animate=True, total=None):
        self.stream = stream
        self.clock = clock
        self.width = width or (lambda: shutil.get_terminal_size((80, 24)).columns)
        self.mode = "off" if quiet else mode
        self.quiet = quiet
        self.live = self.mode == "auto" and bool(getattr(stream, "isatty", lambda: False)())
        self.animate = animate
        self.total = total
        self.finished = 0
        self.states = Counter()
        self.last = None
        self.last_draw = float("-inf")
        self.line_length = 0
        self.closed = False
        self.lock = threading.RLock()
        self.stop = threading.Event()
        self.worker = None
        self.items_in_run = 0
        self.activity_started = clock()

    def update(self, event):
        kind = event["event_type"]
        attrs = event["attributes"]
        if kind not in {"conversion_started", "conversion_finished", "batch_planned", "item_started", "item_finished", "stage_started", "stage_finished", "progress", "sample_started", "sample_finished", "study_discovered", "preparation_outcome"}:
            return
        with self.lock:
            if kind == "conversion_started":
                self.closed = False
                self.items_in_run = 0
            if kind == "batch_planned":
                self.total = attrs.get("inputs")
            if kind == "item_finished":
                self.finished += 1
                self.items_in_run += 1
                self.states[event["status"]] += 1
            if kind == "conversion_finished" and not self.items_in_run:
                self.finished += 1
                self.states[event["status"]] += 1
            if kind in {"stage_started", "item_started"}:
                self.activity_started = self.clock()
            self.last = event
            if self.mode == "plain" and event["level"] != "DEBUG" and kind in {"conversion_started", "conversion_finished", "stage_started", "stage_finished", "item_finished", "progress"}:
                marker = {"running":"RUN", "completed":"OK", "complete":"OK", "partial":"PARTIAL",
                          "failed":"FAIL", "skipped":"SKIP"}.get(event["status"], "RUN")
                description = self._description(event)
                if kind in {"item_finished", "conversion_finished"}:
                    finished = f"{self.finished}/{self.total}" if self.total is not None else str(self.finished)
                    counts = " ".join(f"{key}={self.states[key]}" for key in ("complete", "partial", "failed", "skipped"))
                    description += f" | {finished} inputs finished | {counts}"
                self.stream.write(f"[{marker}] {description}\n")
                self.stream.flush()
            if self.live and self.animate and self.worker is None and kind != "conversion_finished":
                self.stop.clear()
                self.worker = threading.Thread(target=self._animate, name="msc-terminal-progress", daemon=True)
                self.worker.start()
        if kind == "conversion_finished":
            self.close()
        else:
            self.draw()

    def _description(self, event):
        attrs = event["attributes"]
        bits = [str(attrs.get("dataset_id") or attrs.get("item_id") or attrs.get("source") or event["component"]),
                str(event.get("stage") or event["event_type"])]
        if attrs.get("total") is not None:
            bits.append(f"{attrs.get('completed', 0)}/{attrs['total']} {attrs.get('unit', 'units')}")
        elif "completed" in attrs:
            bits.append(f"{attrs['completed']} processed")
        if event.get("status") == "running":
            bits.append(f"{self.clock() - self.activity_started:.1f}s")
        elif event.get("duration_seconds") is not None:
            bits.append(f"{event['duration_seconds']:.1f}s")
        return " | ".join(bits)

    def _animate(self):
        while not self.stop.wait(.25):
            self.draw()

    def draw(self):
        with self.lock:
            now = self.clock()
            if not self.live or self.closed or self.last is None or now - self.last_draw < .25:
                return
            self.last_draw = now
            if self.total is not None and self.total > 0:
                done = min(10, int(10 * self.finished / self.total))
                prefix = f"[{'#'*done}{'-'*(10-done)}] {self.finished}/{self.total} inputs finished"
            else:
                prefix = f"[{ '|/-\\'[int(now*4)%4] }] {self.finished} inputs finished"
            counts = " ".join(f"{key}={self.states[key]}" for key in ("complete", "partial", "failed", "skipped") if self.states[key])
            line = prefix + (" " + counts if counts else "") + " | " + self._description(self.last)
            line = line[:max(1, self.width()-1)]
            self._clear()
            self.stream.write("\r" + line)
            self.line_length = len(line)
            self.stream.flush()

    def _clear(self):
        if self.line_length:
            self.stream.write("\r" + " " * self.line_length + "\r")
            self.line_length = 0

    def message(self, text):
        with self.lock:
            self._clear()
            self.stream.write(text + "\n")
            self.stream.flush()
        self.draw()

    def close(self):
        self.stop.set()
        worker = self.worker
        if worker is not None and worker is not threading.current_thread():
            worker.join(timeout=2)
        with self.lock:
            self._clear()
            self.stream.flush()
            self.worker = None
            self.closed = True


class ConsoleHandler(logging.Handler):
    def __init__(self, stream, *, threshold, mode="auto", quiet=False, total=None):
        super().__init__(logging.DEBUG)
        self.threshold = threshold
        self.progress = ProgressRenderer(stream, mode=mode, quiet=quiet, total=total)
        self.setFormatter(EventFormatter())
        self.results = Counter()
        from .support import SupportDetails
        self.support = SupportDetails()
        self.items = []
        self.waits = set()
        self.pending = {}
        self.runs_with_items = set()
        self._msc_owned = True

    def emit(self, record):
        from .summaries import _Groups, _item_lines
        event = event_for(record)
        self.progress.update(event)
        kind, attrs, run_id = event['event_type'], event['attributes'], event['run_id']
        key = (run_id, attrs.get('item_id'))
        if kind == 'internal_failure':
            self.support.add(attrs, source=attrs.get('source'), frames=attrs.get('causes'))
            return
        if kind == 'provider_wait':
            wait = (key, attrs.get('provider'))
            if not self.progress.quiet and self.progress.mode != 'off' and wait not in self.waits:
                self.waits.add(wait)
                self.progress.message(f"Waiting for {attrs['provider']} ({attrs['delay_seconds']:.0f} seconds). MSC will continue automatically.")
            return
        if kind == 'diagnostic':
            if attrs.get('correlation_id') and record.levelno >= logging.WARNING:
                self.support.add(attrs | {'stage': event['stage']}, source=attrs.get('source'))
            if record.levelno < self.threshold and not (attrs.get('archive_files') or attrs.get('archive_verification')):
                return
            self.pending.setdefault(key, _Groups(verbose=self.threshold <= logging.INFO,
                detailed=self.threshold <= logging.DEBUG)).add(
                attrs | {'stage': event['stage'], 'severity': event['level'].lower()})
            return
        if kind == 'item_finished' or (kind == 'conversion_finished' and run_id not in self.runs_with_items):
            if kind == 'item_finished':
                self.runs_with_items.add(run_id)
                self.items.append((attrs.get('source') or attrs.get('item_id'), event['status'],
                                   attrs.get('validation'), attrs.get('skip_reason'), attrs.get('artifact_paths') or {}))
                if attrs.get('error'):
                    self.support.add({}, source=attrs.get('source'), envelope=attrs['error'], retry_at=attrs.get('retry_at'))
            self.results[event['status']] += 1
            if attrs.get('diagnostic'):
                d = attrs['diagnostic']
                self.support.add(d, source=attrs.get('source'), envelope=attrs.get('error'))
                if getattr(logging, d.get('severity', 'error').upper()) >= self.threshold:
                    self.pending.setdefault(key, _Groups(verbose=self.threshold <= logging.INFO,
                        detailed=self.threshold <= logging.DEBUG)).add(d)
            group = self.pending.pop(key, None)
            if not self.progress.quiet:
                for line in _item_lines(attrs.get('source'), attrs.get('item_id'), event['status'], attrs.get('artifact_paths') or {}):
                    self.progress.message(line)
                if group and group.archive:
                    paths = tuple((attrs.get('artifact_paths') or {}).values())
                    if all(any(path.endswith(ext) for path in paths) for ext in ('.idf.txt', '.sdrf.txt')):
                        self.progress.message('  MSC wrote the study description (IDF) and sample table (SDRF) listed above.')
                    for line in group.archive_lines():
                        self.progress.message(line)
            if group:
                for line in group.lines():
                    self.progress.message(line)
            if kind == 'conversion_finished':
                self.flush_repeats(run_id)
            return
        if kind == 'conversion_finished':
            self.flush_repeats(run_id)
            self.runs_with_items.discard(run_id)
            return
        if kind == 'provider_issue':
            return
        if record.levelno < self.threshold:
            return
        if self.progress.mode == 'plain' and record.levelno >= logging.INFO and kind in {'conversion_started', 'stage_started', 'stage_finished', 'progress'}:
            return
        self.progress.message(self.format(record))

    def flush_repeats(self, run_id=None):
        for key, group in list(self.pending.items()):
            if run_id is None or key[0] == run_id:
                for line in group.lines():
                    self.progress.message(line)
                del self.pending[key]

    def finish_command(self, code, reporting_failed=False, *, interrupted=False):
        if self.progress.quiet:
            return
        status = 'complete' if code == 0 else 'partial' if self.results['complete'] or self.results['partial'] else 'failed'
        if interrupted:
            status = 'interrupted'
        if reporting_failed:
            status += '; reporting failed'
        self.progress.message('Conversion: ' + status)
        if self.results:
            self.progress.message(' '.join(f'{key}={self.results[key]}' for key in ('complete', 'partial', 'failed', 'skipped')))

        if reporting_failed and not self.results:
            self.progress.message('No study files were written.')
        elif reporting_failed and self.results['complete'] and not (self.results['failed'] or self.results['partial']):
            self.progress.message('The study files were saved. Check the separate report or log destination.')
        for source, state, validation, skipped, paths in self.items:
            if skipped == 'duplicate_input':
                self.progress.message(f'{source} — duplicate input, already handled.')
            elif skipped == 'interrupted_before_start':
                self.progress.message(f'{source} — unattempted when the command was interrupted. Include it in your next run.')
            elif skipped == 'fail_fast':
                self.progress.message(f'{source} — unattempted after the earlier failure. Include it in your next run.')
            elif state in {'failed', 'interrupted'}:
                self.progress.message(f'{source} — {state}. Retry this input after addressing the reported problem.')
            elif state == 'partial':
                instruction = 'Validation failed. Review these files before use.' if validation == 'invalid' else 'Review the missing information before using the listed files.'
                self.progress.message(f'{source} — {instruction}')
            if reporting_failed or interrupted:
                for name, path in paths.items():
                    if 'bundle_pointer' not in name:
                        self.progress.message(f'  File written: {path}')
        for line in self.support.lines():
            self.progress.message(line)

    def close(self):
        self.flush_repeats()
        self.progress.close()
        super().close()


def register_configuration(args, logger, handlers, previous):
    session = _session.get()
    if session is not None:
        session.update(args=args, logger=logger, handlers=handlers, previous=previous)


def _sink_failed():
    session = _session.get()
    if session is not None and not session.get('reporting_failed'):
        session['reporting_failed'] = True
        # Deliberately bypass logging: a failing handler cannot report itself.
        name = getattr(session.get('args'), 'log_file', None)
        from ..runtime_contracts import SafeErrorEnvelope
        envelope = SafeErrorEnvelope.from_exception(OSError(), stage='logging', location=name)
        console = next((h for h in session.get('handlers', ()) if isinstance(h, ConsoleHandler)), None)
        if console is not None:
            console.support.add({'code':'reporting_failed'}, envelope=envelope.to_dict())
        try:
            sys.stderr.write(f'ERROR [reporting_failed]: MSC could not write the log {envelope.location or ""}. Check its destination.\n')
        except (OSError, ValueError):
            pass  # A closed stderr must not replace the conversion error.


class SafeFileHandler(logging.FileHandler):
    """Disable a failed sink without logging's raw traceback fallback."""
    failed = False

    def handleError(self, record):
        self.failed = True
        _sink_failed()

    def emit(self, record):
        if not self.failed:
            try:
                super().emit(record)
            except Exception:
                self.handleError(record)

    def flush(self):
        if not self.failed:
            try:
                super().flush()
            except Exception:
                self.handleError(None)

    def close(self):
        try:
            super().close()
        except Exception:
            self.handleError(None)
            self.stream = None
            logging.Handler.close(self)


def cli_entrypoint(fn):
    """Release CLI-owned sinks even when argparse, conversion or output fails."""
    @wraps(fn)
    def wrapped(*args, **kwargs):
        _cli_lock.acquire()
        session = {}
        token = _session.set(session)
        from meta_standards_converter.operational_events import _sink_failure, _reserved_outputs
        failure_token = _sink_failure.set(_sink_failed)
        reserved_token = _reserved_outputs.set(frozenset())
        code = None
        interrupted = None
        request_exit = False
        try:
            try:
                code = fn(*args, **kwargs)
            except KeyboardInterrupt as error:
                interrupted = error
                code = 130
            except Exception as error:
                from meta_standards_converter.diagnostics import RequestError, ReportDestinationError
                from .common import record_safe_cli_error
                request_exit = isinstance(error, ReportDestinationError)
                if isinstance(error, RequestError) and not request_exit:
                    sys.stderr.write('error: ' + str(error) + '\n')
                    raise SystemExit(2) from None
                record_safe_cli_error(logging.getLogger(fn.__module__), error,
                                      location=getattr(error, 'location', None) or fn.__module__.rsplit('.', 1)[-1], stage='command')
                code = 1
            for handler in session.get('handlers', ()):
                if isinstance(handler, logging.FileHandler):
                    # Closing can itself fail. Finalize requested files before
                    # deciding the exit code and printing command totals.
                    session['logger'].removeHandler(handler)
                    handler.close()
            failed = bool(session.get('reporting_failed'))
            if failed:
                code = 1
            console = next((h for h in session.get('handlers', ()) if isinstance(h, ConsoleHandler)), session.get('early_console'))
            if console is not None:
                console.flush_repeats()
                console.finish_command(code, failed, interrupted=interrupted is not None)
            if interrupted is not None:
                raise interrupted
            if request_exit:
                raise SystemExit(2)
            return code
        finally:
            try:
                for handler in session.get("handlers", ()):
                    session["logger"].removeHandler(handler)
                    handler.close()
                if session.get("early_console"):
                    session["early_console"].close()
                if "previous" in session:
                    session["logger"].setLevel(session["previous"][0])
                    session["logger"].propagate = session["previous"][1]
            finally:
                _sink_failure.reset(failure_token)
                _reserved_outputs.reset(reserved_token)
                _session.reset(token)
                _cli_lock.release()
    return wrapped


def human_summary(status, *, counts=None, artifacts=()):
    """Render compact human results to stderr, leaving stdout for data."""
    print("Conversion: " + status, file=sys.stderr)
    if counts:
        print(" ".join(f"{key}={value}" for key, value in counts.items()), file=sys.stderr)
    for identity, name, path in artifacts:
        print(f"  {identity} {name}: {path}", file=sys.stderr)
