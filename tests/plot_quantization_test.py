"""Inspect both grouping modes, explicit baselines, log axes and real zero limits."""
import csv
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import plot_quantization as plot

with tempfile.TemporaryDirectory() as directory:
    root = Path(directory)
    curves = [("float", None, None), ("q_5_5_5_4_3_5_d0.7", "5;5;5;4;3;5", .7),
              ("q_5_5_5_4_3_5_d0.8", "5;5;5;4;3;5", .8),
              ("q_6_7_6_5_4_6_d0.8", "6;7;6;5;4;6", .8)]
    files = []
    for name, widths, step in curves:
        path = root / f"{name}.csv"
        with path.open("w", newline="") as stream:
            stream.write(f"# hx=assets/quantum/surface_d5/hx.txt\n# code=surface_d5\n"
                         f"# QUANTIZATION_MODE={'ON' if widths else 'OFF'} widths={widths or 'none'} resolution={step or 'none'}\n")
            writer = csv.writer(stream)
            writer.writerow(["p", "experiment", "frames", "failures", "ler"])
            for p, failures in ((.03, 0), (.1, 2)):
                writer.writerow([p, name, 20, failures, failures / 20])
        files.append(path)
    originals = [path.read_bytes() for path in files]
    figures = []
    close = plot.plt.close

    def capture(figure):
        if hasattr(figure, "axes"):
            figures.append(figure)
        close(figure)

    plot.plt.close = capture
    for mode in ("resolution", "widths"):
        figures.clear()
        output = root / mode
        sys.argv = ["plot_quantization.py", *map(str, files), "--output-dir", str(output), "--pdf"]
        if mode == "widths":
            sys.argv += ["--fixed-baseline", curves[2][0]]
        plot.main()
        assert len(figures) == 2 and len(list(output.glob("*.png"))) == 2 and len(list(output.glob("*.pdf"))) == 2
        for figure in figures:
            ax = figure.axes[0]
            assert ax.get_xscale() == ax.get_yscale() == "log"
            assert "surface_d5" in ax.get_title()
            labels = [curve.get_label() for curve in ax.containers]
            assert "Float (OFF)" in labels
            assert len([label for label in labels if label.startswith("Fixed baseline")]) == (mode == "widths")
            assert all(list(curve.lines[0].get_xdata()) == [.1] for curve in ax.containers)
            assert all(list(curve.lines[0].get_ydata()) == [.1] for curve in ax.containers)
            assert any("one-sided" in text.get_text() for text in ax.get_legend().texts)
    assert [path.read_bytes() for path in files] == originals
print("Quantization plots: grouping, explicit float/fixed baselines, log-log axes, zero limits, PNG/PDF passed")
