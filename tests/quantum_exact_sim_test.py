"""Exercise the streaming driver, including the no-post and paired cases."""
import csv
import itertools
import subprocess
import sys

exe, hx, hz = sys.argv[1:]


def run(p, frames, *limits):
    return subprocess.run([exe, hx, hz, str(p), str(frames), "8", "2026", "0", *map(str, limits)],
                          text=True, capture_output=True)


assert run(.75, 10, 1).returncode != 0
assert run(.03, 10, 0).returncode != 0
assert run(.03, 10, 5, 5).returncode != 0
empty = run(.000001, 20, 1)
assert empty.returncode == 0 and "exact_calls=0 " in empty.stderr
assert len(empty.stdout.splitlines()) == 21

data = run(.12, 256, 1, 16, 32)
assert data.returncode == 0, data.stderr
calls = failures = direct = 0
for frame, group in itertools.groupby(csv.DictReader(data.stdout.splitlines()), lambda row: int(row["frame"])):
    assert frame == calls
    calls += 1
    bp = next(group)
    assert bp["method"] == "QNMS" and 1 <= int(bp["bp_iterations"]) <= 8
    if int(bp["matched"]):
        direct += 1
        assert not list(group)
        continue
    failures += 1
    assert bp["bp_iterations"] == "8"
    records = {(int(row["L"]), row["method"]): row for row in group}
    assert len(records) == 12
    for limit in (1, 16, 32):
        pw, off, strict, dai = (records[limit, name] for name in ("PW-OFF","SWT-OFF","SWT-TRIVIAL","SWT-DAI"))
        assert int(off["eval"]) == int(pw["eval"]) == limit
        assert 1 <= int(dai["eval"]) <= int(strict["eval"]) <= limit
        assert strict["changed"] == "0" and strict["wrong"] == off["wrong"]
        for r in (pw,off,strict,dai):
            assert 1 <= int(r["best"]) <= int(r["eval"]) == int(r["pop"])
            assert int(r["first"]) <= int(r["eval"]) and (int(r["first"]) or int(r["wrong"]))
assert calls == 256 and failures and direct
assert f"bp_calls={calls} failed={failures} exact_calls={12*failures} " in data.stderr
print(data.stderr)
