"""Check the account windows and absolute stop time during an exact batch."""

import json
from datetime import datetime
from pathlib import Path
import runpy
from time import monotonic

from resume_research_queue import BEIJING, read_windows


def add_budget_arguments(parser):
    parser.add_argument("--stop-at", type=datetime.fromisoformat)
    parser.add_argument("--usage-reader", type=Path)
    parser.add_argument("--usage-log", type=Path)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--minimum-remaining", type=int, default=5)


class Budget:
    def __init__(self, args):
        if args.stop_at is not None and args.stop_at.tzinfo is None:
            raise ValueError("the stop time needs a timezone")
        self.args = args
        self.reader = None if args.usage_reader is None else runpy.run_path(str(args.usage_reader))["get_quota"]
        self.last = float("-inf")

    def check(self, force=False):
        if self.args.stop_file is not None and self.args.stop_file.exists():
            raise InterruptedError("stop requested")
        if self.args.stop_at is not None and datetime.now(BEIJING) >= self.args.stop_at:
            raise InterruptedError("deadline")
        if self.reader is not None and (force or monotonic() - self.last >= 30):
            reading = read_windows(self.reader, self.args.minimum_remaining)
            self.last = monotonic()
            if self.args.usage_log is not None:
                with self.args.usage_log.open("a", encoding="utf-8", newline="\n") as stream:
                    stream.write(json.dumps(reading) + "\n")
            if not reading["permitted"]:
                raise InterruptedError("usage below the minimum" if reading["windows"] else "usage unavailable")
        if self.args.stop_at is not None and datetime.now(BEIJING) >= self.args.stop_at:
            raise InterruptedError("deadline")

    def stop(self):
        self.check()
        return False
