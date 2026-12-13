"""Run a saved research queue with the official Codex usage and a fixed cutoff."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import ctypes
from datetime import datetime, timedelta, timezone
from hashlib import sha256
import json
from pathlib import Path
import runpy
import subprocess
import sys
from time import monotonic, sleep

from collect_local_searches import SOLVED, read_receipt, write_atomic


BEIJING = timezone(timedelta(hours=8))
WINDOWS = {300, 10080}
EXCLUDED = {"INFEASIBLE", "EXCLUDED"}
SCRIPTS = {
    "search_aligned_golay_cpsat.py": "aligned Golay bases",
    "search_equivariant_t_cpsat.py": "signed equivariant periodic T-sequences",
    "search_hanson_border.py": "quotient-border four words",
    "search_modular_t_matrices.py": "multiplicative coset periodic T-sequences",
    "search_quadratic_translate_gs_cpsat.py": "four words on quadratic-character cells",
}
FLAGS = getattr(subprocess, "CREATE_NO_WINDOW", 0)


def now():
    return datetime.now(BEIJING).isoformat(timespec="seconds")


def load(path):
    path = Path(path)
    for attempt in range(8):
        try:
            return json.loads(path.read_bytes())
        except PermissionError:
            if attempt == 7:
                raise
            sleep(0.05 * (attempt + 1))


def save(path, record):
    write_atomic(path, (json.dumps(record, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))


def reproduces(record, path, *, ignore=()):
    def comparable(value):
        return json.dumps({key:item for key,item in value.items() if key not in ignore}, sort_keys=True)

    return comparable(record) == comparable(load(path))


def receipt_paths(results, case):
    return sorted(results.glob(f"{case}_dec07_attempt*.json"))


def job_from(item, phase, source, index):
    job = {key: item[key] for key in ("order", "case", "script", "args", "attempt", "remaining_seconds")}
    if job["script"] not in SCRIPTS or not job["case"].replace("_", "").isalnum():
        raise ValueError(f"unrecognized search case {job['case']}")
    if any(flag in job["args"] for flag in ("--stop-file", "--output", "--seconds", "--replay", "--random-seed")):
        raise ValueError(f"unexpected dispatch option for {job['case']}")
    return {**job, "phase": phase, "source": str(source), "source_index": index,
            "sequence_family": SCRIPTS[job["script"]], "errors": 0}


def initial_queue(pause_file, results):
    pause = load(pause_file)
    indexed = []
    historical = {}
    for info in pause["queue_evidence"].values():
        path = Path(info["path"])
        if sha256(path.read_bytes()).hexdigest() != info["sha256"]:
            raise ValueError(f"queue digest differs for {path}")
        queue = load(path)
        indexed.append((path, queue))
        for item in queue["finished"]:
            proof = load(item["receipt"])
            if (proof["order"], proof["status"], proof["seconds_limit"], proof["random_seed"]) != (
                item["order"], item["status"], item["budget_seconds"], item["random_seed"]
            ):
                raise ValueError(f"completed receipt differs for {item['case']}")
            historical[item["case"]] = item["receipt"]

    jobs, skipped = [], []
    for index, item in enumerate(pause["suspended"]):
        job = job_from(item, 0, pause_file, index)
        proof = load(item["raw_receipt"])
        if (proof["order"], proof["status"], proof["group"], proof["elapsed_seconds"]) != (
            item["order"], "UNKNOWN", item["group"], item["elapsed_seconds"]
        ):
            raise ValueError(f"interrupted receipt differs for {item['case']}")
        job.update(previous_receipt=item["raw_receipt"], previous_seed=proof["random_seed"],
                   previous_elapsed_seconds=proof["elapsed_seconds"])
        jobs.append(job)

    queued = {}
    for path, queue in indexed:
        for index, item in enumerate(queue["pending"]):
            if item["state"] != "queued":
                continue
            name = item["case"]
            phase = 1 if item["order"] in (2876, 3004) else 2
            job = job_from(item, phase, path, index)
            if name in historical:
                skipped.append({**job, "reason": "finished_before_this_run", "receipt": historical[name]})
                continue
            if name in queued:
                raise ValueError(f"duplicate queued case {name}")
            queued[name] = job
    expected = {int(n): count for n, count in pause["unstarted_by_order"].items()}
    if Counter(j["order"] for j in queued.values()) != expected:
        raise ValueError("the queue does not match the handoff counts")
    jobs.extend(queued.values())
    pending = []
    for ordinal, job in enumerate(sorted(jobs, key=lambda j: j["phase"])):
        job["ordinal"] = ordinal
        prior = receipt_paths(results, job["case"])
        last = next((path for path in reversed(prior) if load(path)["status"] in EXCLUDED | SOLVED), None)
        if last is not None:
            skipped.append({**job, "reason": "terminal_receipt", "receipt": last.as_posix()})
            continue
        if prior and (job["phase"] != 0 or any(path.name != Path(job["previous_receipt"]).name for path in prior)):
            raise ValueError(f"reconcile later receipts for {job['case']}")
        pending.append(job)
    return pending, skipped, len(historical)


def queue_for(args):
    if args.pause:
        return initial_queue(args.pause, args.output.parent)
    if args.continue_from:
        checkpoint = load(args.continue_from)
        if checkpoint["active"] or checkpoint["pending_witness_replays"]:
            raise ValueError("reconcile the listed in-flight work before resuming")
        pending = [{**job, "errors": 0} for job in checkpoint["pending"] + checkpoint["failed"]
                   if job["remaining_seconds"] > 0]
        return pending, [], len(checkpoint["completed"])
    pending, skipped = [], []
    for index, item in enumerate(load(args.supplement)["jobs"]):
        job = job_from(item, item["phase"], args.supplement, index)
        if paths := receipt_paths(args.output.parent, job["case"]):
            skipped.append({**job, "reason": "existing_attempt", "receipt": paths[-1].as_posix()})
        else:
            pending.append({**job, "ordinal": index})
    return pending, skipped, 0


def read_windows(reader, minimum):
    failures = []
    for attempt in range(2):
        try:
            windows = reader()
            if len(windows) != 2 or {row["minutes"] for row in windows} != WINDOWS or any(
                type(row["resetsAt"]) is not int or not 0 <= row["remaining"] <= 100 for row in windows
            ):
                raise ValueError("both the five-hour and weekly windows are required")
            windows = [{**row, "reset_beijing": datetime.fromtimestamp(row["resetsAt"], BEIJING).isoformat()}
                       for row in windows]
            permitted = min(row["remaining"] for row in windows) >= minimum
            return {"at": now(), "windows": windows, "permitted": permitted, "retry_errors": failures}
        except (OSError, TimeoutError, ValueError, KeyError, TypeError, subprocess.SubprocessError) as error:
            failures.append(f"{type(error).__name__}: {error}")
            if attempt == 0:
                sleep(1)
    return {"at": now(), "windows": None, "permitted": False, "retry_errors": failures}


class Run:
    def __init__(self, args):
        self.args = args
        self.results = args.output.parent
        self.state = args.state
        self.state.mkdir(parents=True, exist_ok=True)
        (self.state / "receipts").mkdir(exist_ok=True)
        self.pending, self.skipped, self.historical = queue_for(args)
        self.running = {}
        self.replays = {}
        self.finished = []
        self.failed = []
        self.pauses = []
        self.last_quota = None
        self.last_valid_quota = None
        self.paused = False
        self.started_at = now()
        self.reader = runpy.run_path(str(args.usage_reader))["get_quota"]
        self.event_path = args.output.with_suffix(".jsonl")
        self.solver_stop = args.deadline - timedelta(seconds=args.reserve_seconds)

    def event(self, event, **fields):
        with self.event_path.open("a", encoding="utf-8", newline="\n") as stream:
            stream.write(json.dumps({"at": now(), "event": event, **fields}, ensure_ascii=False) + "\n")

    def snapshot(self, state):
        save(self.args.output, {
            "state": state, "started_at": self.started_at, "recorded_at": now(),
            "deadline_beijing": self.args.deadline.isoformat(), "solver_stop_beijing": self.solver_stop.isoformat(),
            "minimum_window_remaining_percent": self.args.minimum, "workers": self.args.workers,
            "handoff": (self.args.pause or self.args.continue_from or self.args.supplement).as_posix(),
            "events": self.event_path.as_posix(),
            "prior_finished_count": self.historical, "skipped": self.skipped,
            "last_quota": self.last_quota, "last_valid_quota": self.last_valid_quota, "pauses": self.pauses,
            "completed": self.finished, "pending": self.pending, "failed": self.failed,
            "active": [{**v["job"], **v["start"], "pid": v["process"].pid} for v in self.running.values()],
            "pending_witness_replays": [v["result"] for v in self.replays.values()],
        })

    def start(self, job, quota):
        amount = job["remaining_seconds"]
        attempt = job["attempt"] + 1
        seed = job["previous_seed"] + 1 if "previous_seed" in job else 202710001 + 10 * job["ordinal"]
        name = f"{job['case']}_dec07_attempt{attempt}.json"
        receipt = self.state / "receipts" / name
        if receipt.exists() or (self.results / name).exists():
            raise FileExistsError(name)
        stop = self.state / f"stop-{job['ordinal']}-{attempt}"
        command = [sys.executable, "-B", str(Path("tools") / job["script"]), *job["args"],
                   "--seconds", str(amount), "--random-seed", str(seed), "--stop-file", str(stop),
                   "--output", str(receipt)]
        with receipt.with_suffix(".log").open("wb") as stream:
            process = subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT, creationflags=FLAGS)
        start = {"order": job["order"], "case": job["case"], "attempt": attempt, "seconds": amount,
                 "seed": seed, "started_at": now(), "windows_at_start": quota["windows"]}
        self.running[job["ordinal"]] = {"job": job, "start": start, "process": process,
                                        "stop": stop, "receipt": receipt}
        self.event("started", **start, script=job["script"], args=job["args"], pid=process.pid)

    def stop_searches(self, why):
        deadline = monotonic() + 20
        for active in self.running.values():
            if active["process"].poll() is None and "stop_reason" not in active:
                active["stop"].touch()
                active.update(stop_reason=why, kill_at=deadline)

    def retry(self, job, start, error, elapsed=0):
        left = max(0, round(start["seconds"] - elapsed, 6))
        next_job = {**job, "attempt": start["attempt"], "previous_seed": start["seed"], "remaining_seconds": left,
                    "errors": job["errors"] + 1, "last_error": error}
        self.event("error", case=job["case"], attempt=start["attempt"], remaining_seconds=left, error=error)
        if next_job["errors"] < 2 and left > 0:
            self.pending.insert(0, next_job)
        else:
            self.failed.append(next_job)

    def import_result(self, record):
        receipt, result = record["receipt"], record["result"]
        raw, proof = read_receipt(self.state, result, record["start"])
        target = self.results / receipt.name
        if target.exists() and target.read_bytes() != raw:
            raise FileExistsError(target)
        write_atomic(target, raw)
        result["sha256"] = sha256(raw).hexdigest()
        result["receipt"] = target.as_posix()
        result["group"] = proof["group"]
        for side in ("rows", "columns"):
            result[side] = proof.get(side, "UNKNOWN")
        if result["status"] in SOLVED:
            for side in ("rows", "columns"):
                result[side] = proof["full_matrix"][side]
        self.event(**result)

    def harvest(self):
        for ordinal, record in list(self.running.items()):
            child = record["process"]
            if child.poll() is None:
                if monotonic() >= record.get("kill_at", float("inf")):
                    child.kill()
                continue
            job, start, receipt = record["job"], record["start"], record["receipt"]
            if child.returncode != 0 or not receipt.exists():
                self.retry(job, start, f"solver exited {child.returncode}. Log: {receipt.with_suffix('.log')}")
                del self.running[ordinal]
                continue
            proof = load(receipt)
            elapsed = proof["elapsed_seconds"]
            status = proof["status"]
            if status not in EXCLUDED | SOLVED | {"UNKNOWN"}:
                raise ValueError(f"unrecognized solver status {status}")
            stop = record.get("stop_reason")
            left = max(0, round(start["seconds"] - elapsed, 6)) if status == "UNKNOWN" and stop else 0
            kind = "witness" if status in SOLVED else "checkpoint" if left else "finished"
            result = {**job, **start, "event": kind, "status": status, "receipt": receipt.name,
                      "elapsed_seconds": elapsed, "remaining_seconds": left, "stop_reason": stop,
                      "finished_at": now()}
            record["result"] = result
            if kind == "witness":
                replay_file = receipt.with_suffix(".verify.txt")
                command = [sys.executable, "-B", str(Path("tools") / job["script"]), "--replay", str(receipt)]
                with replay_file.open("wb") as stream:
                    record["replay"] = subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT,
                                                        creationflags=FLAGS)
                for side in ("rows", "columns"):
                    result[side] = proof["full_matrix"][side]
                self.replays[ordinal] = record
                self.event("candidate", case=job["case"], order=job["order"], receipt=str(receipt))
                del self.running[ordinal]
                continue
            self.import_result(record)
            if left:
                self.pending.append({**job, "attempt": start["attempt"], "remaining_seconds": left,
                                     "previous_seed": start["seed"], "previous_receipt": result["receipt"],
                                     "previous_elapsed_seconds": elapsed})
            else:
                self.finished.append(result)
            del self.running[ordinal]
        for ordinal, record in list(self.replays.items()):
            replay = record["replay"]
            if replay.poll() is None:
                continue
            if replay.returncode:
                self.retry(record["job"], record["start"], f"witness replay exited {replay.returncode}")
                del self.replays[ordinal]
                continue
            self.import_result(record)
            self.finished.append(record["result"])
            del self.replays[ordinal]

    def phases(self):
        self.pending.sort(key=lambda job: (job["phase"], job["ordinal"]))
        phase = min((a["job"]["phase"] for a in self.running.values()), default=float("inf"))
        return bool(self.pending) and self.pending[0]["phase"] <= phase

    def run(self):
        self.event("begin", original_checkpoints=sum(j["phase"] == 0 for j in self.pending),
                   original_queue=sum(j["phase"] > 0 for j in self.pending), workers=self.args.workers,
                   deadline_beijing=self.args.deadline.isoformat(), solver_stop_beijing=self.solver_stop.isoformat())
        self.snapshot("starting")
        future = None
        checked = float("-inf")
        snapshot = float("-inf")
        cutoff = None
        with ThreadPoolExecutor(max_workers=1) as pool:
            try:
                while True:
                    wall = datetime.now(BEIJING)
                    if (self.state / "halt").exists():
                        cutoff = "manual_stop"
                    elif wall >= self.solver_stop:
                        cutoff = "deadline"
                    if cutoff:
                        self.stop_searches(cutoff)
                    self.harvest()
                    if cutoff and not (self.running or self.replays):
                        break
                    if not (self.pending or self.running or self.replays):
                        cutoff = "queue_exhausted"
                        break

                    if future is not None and future.done():
                        quota = future.result()
                        self.last_quota = quota
                        checked = monotonic()
                        self.event("quota", **quota)
                        if quota["windows"]:
                            self.last_valid_quota = quota
                        if not quota["permitted"]:
                            why = "quota_below_minimum" if quota["windows"] else "quota_unavailable"
                            self.stop_searches(why)
                            if not self.paused:
                                self.pauses.append({"reason": why, "quota": quota,
                                                    "last_valid_quota": self.last_valid_quota})
                                self.event("pause", reason=why, quota=quota)
                            self.paused = True
                        elif self.paused and not self.running:
                            self.paused = False
                            self.event("resume", quota=quota)
                        if (not cutoff and not self.paused and quota["permitted"] and self.phases()
                                and len(self.running) + len(self.replays) < self.args.workers
                                and datetime.now(BEIJING) < self.solver_stop):
                            self.start(self.pending[0], quota)
                            self.pending.pop(0)
                        future = None
                        self.snapshot("stopping" if cutoff else "paused" if self.paused else "running")
                    if not cutoff and future is None:
                        can_dispatch = (not self.paused and self.phases() and
                                        len(self.running) + len(self.replays) < self.args.workers)
                        if can_dispatch or monotonic() - checked >= self.args.poll_seconds:
                            future = pool.submit(read_windows, self.reader, self.args.minimum)
                    if monotonic() - snapshot >= 10:
                        self.snapshot("stopping" if cutoff else "paused" if self.paused else "running")
                        snapshot = monotonic()
                    sleep(0.4)
            except BaseException:
                self.stop_searches("runner_error")
                for active in self.running.values():
                    process = active["process"]
                    try:
                        process.wait(timeout=20)
                    except subprocess.TimeoutExpired:
                        process.kill()
                        process.wait(timeout=5)
                self.snapshot("runner_error")
                raise
        self.snapshot(cutoff)
        self.event("end", reason=cutoff, completed=len(self.finished), pending=len(self.pending), failed=len(self.failed))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--pause", type=Path)
    source.add_argument("--continue-from", type=Path)
    source.add_argument("--supplement", type=Path)
    parser.add_argument("--deadline", type=datetime.fromisoformat, required=True)
    parser.add_argument("--reserve-seconds", type=int, default=180)
    parser.add_argument("--minimum", type=int, default=15)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--poll-seconds", type=int, default=30)
    parser.add_argument("--usage-reader", type=Path, required=True)
    parser.add_argument("--state", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--validate-only", action="store_true")
    args = parser.parse_args()
    if args.deadline.tzinfo is None or args.workers < 1 or args.poll_seconds < 1 or args.reserve_seconds < 0:
        parser.error("a zoned absolute deadline and valid worker and timing limits are required")
    if args.validate_only:
        pending, skipped, historical = queue_for(args)
        print(json.dumps({"counts": dict(Counter(j["phase"] for j in pending)), "skipped": len(skipped),
                          "prior_finished": historical}))
        return
    if args.output.exists() or args.output.with_suffix(".jsonl").exists():
        parser.error("the run output already exists")
    run = Run(args)
    awake = ctypes.windll.kernel32.SetThreadExecutionState if sys.platform == "win32" else lambda _: None
    awake(0x80000001)
    try:
        run.run()
    finally:
        awake(0x80000000)


if __name__ == "__main__":
    main()
