"""Independent accounting of a restart at accepted macro step three."""
from hashlib import sha256
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

program = str(Path(sys.argv[1]).resolve())

def invoke(*args, check=True):
    return run([program, *map(str,args)], capture_output=True, check=check)

with TemporaryDirectory() as tmp:
    checkpoint = Path(tmp) / "accepted.chk"
    whole = invoke("whole").stdout
    prefix = invoke("save",checkpoint).stdout
    suffix = invoke("resume",checkpoint).stdout
    assert len(prefix.splitlines()) > 3 and len(suffix.splitlines()) > 3
    assert prefix + suffix == whole
    fields = [r.split(",") for r in whole.decode("ascii").splitlines() if r.startswith("field,")]
    loads = [float.fromhex(r.split(",")[3]) for r in whole.decode("ascii").splitlines()
             if r.startswith("ledger,")]
    last = fields[-1]
    err = max(abs(float.fromhex(t)-302) for t in last[5:])
    discrepancy = abs(sum(loads)-8)
    assert float.fromhex(last[1]) == 1 and err/2 < .01 and discrepancy/8 < .01
    assert int(last[4]) > 0 and int(last[3]) == len(fields) and len(loads) == 2*len(fields)
    header, body = checkpoint.read_bytes().split(b"\n",1)
    fields_in_header = header.split()
    fields_in_header[3] = b"0.24"
    checkpoint.write_bytes(b" ".join(fields_in_header)+b"\n"+body)
    corrupt = invoke("resume",checkpoint,check=False)
    assert corrupt.returncode == 1 and not corrupt.stdout
    assert b"checkpoint CRC-64 mismatch" in corrupt.stderr
    print(f"attempt and ledger trace SHA-256: {sha256(whole).hexdigest()}")
    print(f"accepted={last[3]} rejected={last[4]} final_K_error={err:.11g} source_J_gap={discrepancy:.11g}")
