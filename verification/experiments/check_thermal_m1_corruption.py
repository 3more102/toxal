#!/usr/bin/env python3
"""Stream a syntactically valid mutation into a child; never edit the checkpoint."""
import os
import shutil
import subprocess
import sys
from pathlib import Path


def feed_mutated_checkpoint(source, target):
    source.seek(-2048, os.SEEK_END)
    tail_start = source.tell()
    lines = source.read().splitlines(keepends=True)
    assert lines[-1] == b"end\n" and lines[-2].startswith(b"crc64 ")
    value = lines[-3]
    i = next(i for i, c in enumerate(value) if 48 <= c <= 57)
    prefix_end = tail_start + sum(map(len, lines[:-3])) + i
    source.seek(0)
    left = prefix_end
    while left:
        chunk = source.read(min(left, 1024 * 1024))
        if not chunk:
            raise OSError("Checkpoint truncated during corruption probe")
        target.write(chunk)
        left -= len(chunk)
    assert source.read(1) == value[i:i+1], "Checkpoint changed during probe"
    target.write(b"8" if value[i] == 57 else b"9")
    shutil.copyfileobj(source, target, length=1024 * 1024)


def main():
    profile, cap = sys.argv[1:]
    call = ["bash", "-c", 'ulimit -v "$(("$1"*1024))" && exec ./solve '
            '100000000 moving "$2" corrupt.trace 1 --resume-v2 /dev/stdin corrupt.ledger',
            "verify", cap, profile]
    with (Path("state.chk").open("rb") as source, Path("corrupt.csv").open("wb") as stdout,
          Path("corrupt.err").open("wb") as stderr,
          subprocess.Popen(call, stdin=subprocess.PIPE, stdout=stdout, stderr=stderr) as proc):
        try:
            feed_mutated_checkpoint(source, proc.stdin)
            proc.stdin.close()
            rc = proc.wait()
        except BaseException:
            proc.kill()
            proc.wait()
            raise
    message = Path("corrupt.err").read_text()
    assert rc == 1 and "CRC-64 mismatch" in message, message
    assert Path("corrupt.trace").stat().st_size == 0 and not Path("corrupt.ledger").exists()
    print(message.strip())


if __name__ == "__main__":
    main()
