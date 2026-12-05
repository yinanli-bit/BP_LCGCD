"""Check exact binomial intervals, log-log axes, zero limits and CSV preservation."""
import csv
import math
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import plot_quantum as plot

for n in (1, 10, 100):
    assert math.isclose(plot.binomial_interval(0, n)[1], 1-.05**(1/n), abs_tol=1e-15)
    for k in (1, n//2 or 1, n):
        low, high = plot.binomial_interval(k, n)
        assert 0 < low <= k/n <= high <= 1
        cdf = sum(math.comb(n, j)*low**j*(1-low)**(n-j) for j in range(k))
        assert math.isclose(cdf, .975, abs_tol=1e-11)
        if k < n:
            cdf = sum(math.comb(n, j)*high**j*(1-high)**(n-j) for j in range(k+1))
            assert math.isclose(cdf, .025, abs_tol=1e-11)

with tempfile.TemporaryDirectory() as directory:
    source = Path(directory)/"zero-and-positive.csv"
    fields = ["p", "experiment", "frames", "failures", "ler", "avg_lc_searches", "avg_bp_iterations"]
    with source.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for p, failures in ((.001, 0), (.01, 1), (.1, 7)):
            writer.writerow(dict(p=p, experiment="qnms", frames=20, failures=failures,
                                 ler=failures/20, avg_lc_searches=0, avg_bp_iterations=2))
    original = source.read_bytes()
    figures = []
    close = plot.plt.close

    def capture(figure):
        if hasattr(figure, "axes"):
            figures.append(figure)
        close(figure)

    plot.plt.close = capture
    sys.argv = ["plot_quantum.py", str(source)]
    plot.main()
    ler = next(fig.axes[0] for fig in figures if fig.axes[0].get_ylabel() == "Logical error rate")
    assert ler.get_xscale() == ler.get_yscale() == "log"
    assert list(ler.lines[0].get_xdata()) == [.01, .1]
    assert list(ler.lines[0].get_ydata()) == [.05, .35]
    limits = ler.collections[-1].get_offsets()
    assert math.isclose(float(limits[0, 1]), 1-.05**(1/20), abs_tol=1e-15)
    assert source.read_bytes() == original
    assert (source.parent/"plots"/"ler.png").stat().st_size > 0
print("Plot passed: exact binomial CI, both axes log, zero upper limit, unchanged CSV")
